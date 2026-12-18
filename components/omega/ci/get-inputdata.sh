#!/bin/bash
# Download the CIME inputdata a CIME test needs inside an E3SM container image,
# without building. The test is given as a full CIME test name without machine
# or compiler, as in omega-cime-test.sh. Run as the image's default user in a
# login shell, with the Omega checkout, inputdata and scratch mounted:
#
#   docker run --rm \
#     -v /path/to/Omega:/projects/e3sm/work/Omega \
#     -v /path/to/inputdata:/projects/e3sm/data/inputdata \
#     -v /path/to/scratch:/home/e3sm/e3sm_scratch \
#     ghcr.io/e3sm-project/e3sm-image:gnu13-openmpi4 \
#     bash -l /projects/e3sm/work/Omega/components/omega/ci/get-inputdata.sh \
#     PEM_D_Ln5.T62_oQU240.GOMEGA-NYF
#
# The test is created with create_test, so it has the PE layout and settings it
# runs with. PEM's second case, which CIME only creates when the test is built,
# is set up here by hand with half the tasks, so the MPAS-Seaice graph
# partition for that task count is downloaded as well. The sorted list of all
# files the test needs is written to ~/e3sm_scratch/input_data_list. All three
# mounts must be writable by the e3sm user (uid 1000).
set -euo pipefail

src_dir=${OMEGA_SRC:-/projects/e3sm/work/Omega}
test_name=${1:-}
test_id=get-inputdata
test_root=$HOME/e3sm_scratch/get-inputdata

error() {
    echo "ERROR: $*" >&2
    exit 1
}

if [[ -z "$test_name" ]]; then
    error "usage: $0 TEST"
fi

echo "== CIME machine"
# The images ship the e3sm-container machine, but it has to be enabled
# shellcheck source=/dev/null
source /projects/e3sm/cime/enable.sh
if [[ "${CIME_MACHINE:-}" != e3sm-container ]]; then
    error "CIME_MACHINE is '${CIME_MACHINE:-}', not e3sm-container"
fi

echo "== create_test --no-build $test_name"
rm -rf "$test_root"
mkdir -p "$test_root"
cd "$src_dir/cime/scripts"
./create_test "$test_name" --no-build --test-id "$test_id" \
    --test-root "$test_root" --output-root "$test_root"

shopt -s nullglob
# Only directories: create_test also writes cs.status.$test_id and the like
test_dirs=("$test_root"/*."$test_id"/)
if [[ ${#test_dirs[@]} -ne 1 ]]; then
    error "expected 1 test directory in $test_root, found ${#test_dirs[@]}"
fi
test_dir=${test_dirs[0]%/}
case_dirs=("$test_dir")

# PEM runs its second case with half the tasks of each component, so
# MPAS-Seaice reads a different graph partition file. CIME clones that case,
# in case2/, when the test is built; do the same here, as PEM does.
cd "$test_dir"
if [[ $(./xmlquery --value TESTCASE) == PEM ]]; then
    case2_dir=$test_dir/case2/$(./xmlquery --value CASE)
    echo "== set up PEM's second case in $case2_dir"
    "$src_dir/cime/scripts/create_clone" --clone "$test_dir" --case "$case2_dir" \
        --cime-output-root "$test_dir/case2_output_root"
    cd "$case2_dir"
    for comp in $(./xmlquery --value COMP_CLASSES | tr , ' '); do
        ntasks=$(./xmlquery --value "NTASKS_$comp")
        rootpe=$(./xmlquery --value "ROOTPE_$comp")
        if ((ntasks > 1)); then
            ./xmlchange "NTASKS_$comp=$((ntasks / 2)),ROOTPE_$comp=$((rootpe / 2))"
        fi
    done
    ./case.setup --reset
    case_dirs+=("$case2_dir")
fi

# preview_namelists writes the Buildconf/*.input_data_list files that
# check_input_data reads
lists=()
for case_dir in "${case_dirs[@]}"; do
    echo "== check_input_data --download in $case_dir"
    cd "$case_dir"
    ./preview_namelists
    ./check_input_data --download
    lists+=("$case_dir"/Buildconf/*.input_data_list)
done

# The workflow keys the inputdata cache on this list
cat "${lists[@]}" | sort -u > "$HOME/e3sm_scratch/input_data_list"

rm -rf "$test_root"
