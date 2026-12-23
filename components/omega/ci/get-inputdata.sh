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
# runs with. case.build --dry-run performs any test-specific setup, including
# creating a second case, without building. The sorted list of all files the
# test needs is written to ~/e3sm_scratch/input_data_list. All three mounts must
# be writable by the e3sm user (uid 1000).
set -euo pipefail

src_dir=${OMEGA_SRC:-/projects/e3sm/work/Omega}
test_name=${1:-}
test_id="get-inputdata-${test_name//./-}-$$"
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
cd "$src_dir/cime/scripts"
./create_test "$test_name" --no-build --test-root "$test_root" \
    --output-root "$test_root" --test-id "$test_id"

# create_test resolves the test name and creates <test>.<test-id>.
cd "$test_root"/*."$test_id"/
test_dir=$PWD

# case.build --dry-run performs test-specific setup, including creating case2
# for tests that compare two cases. CIME reports the expected dry-run
# termination as an error after setup is complete, so accept that specific
# result but surface any earlier failure.
echo "== case.build --dry-run in $test_dir"
build_status=0
build_output=$(./case.build --dry-run 2>&1) || build_status=$?
printf '%s\n' "$build_output"
if ((build_status != 0)); then
    case "$build_output" in
    *"Dry-run is only for model builds, please build sharedlibs first"* | \
        *"User requested dry-run only, terminating build"*)
        ;;
    *)
        error "case.build --dry-run failed before completing test setup"
        ;;
    esac
fi

# preview_namelists writes the list of files that check_input_data reads
case_name=$(./xmlquery --value CASE)
case2_dir="$test_dir/case2/$case_name"
lists=()
for case_dir in "$test_dir" "$case2_dir"; do
    [[ -d "$case_dir" ]] || continue
    echo "== check_input_data --download in $case_dir"
    cd "$case_dir"
    ./preview_namelists
    ./check_input_data --download
    lists+=("$case_dir"/Buildconf/*.input_data_list)
done

# The workflow keys the inputdata cache on this list
cat "${lists[@]}" | sort -u >"$HOME/e3sm_scratch/input_data_list"

rm -rf "$test_root"
