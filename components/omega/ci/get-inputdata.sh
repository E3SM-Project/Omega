#!/bin/bash
# Download the CIME inputdata that CIME tests need inside an E3SM container
# image, without building. The tests are given as full CIME test names without
# machine or compiler, as in omega-cime-test.sh. Run as the image's default
# user in a login shell, with the Omega checkout, inputdata and scratch mounted:
#
#   docker run --rm \
#     -v /path/to/Omega:/projects/e3sm/work/Omega \
#     -v /path/to/inputdata:/projects/e3sm/data/inputdata \
#     -v /path/to/scratch:/home/e3sm/e3sm_scratch \
#     ghcr.io/e3sm-project/e3sm-image:gnu13-openmpi4 \
#     bash -l /projects/e3sm/work/Omega/components/omega/ci/get-inputdata.sh \
#     ERS_D_Ln5.T62_oQU240.GOMEGA-NYF PEM_D_Ln5.T62_oQU240.GOMEGA-NYF
#
# The tests are created with create_test, so each has the PE layout and
# settings it runs with. A test that compares two cases (PEM, PET, ...) has its
# second case set up too, so files that only it needs, such as the MPAS-Seaice
# graph partition for PEM's halved task count, are downloaded as well. The
# sorted list of all files the tests need is written to
# ~/e3sm_scratch/input_data_list. All three mounts must be writable by the e3sm
# user (uid 1000).
set -euo pipefail

src_dir=${OMEGA_SRC:-/projects/e3sm/work/Omega}
tests=("$@")
test_id=get-inputdata
test_root=$HOME/e3sm_scratch/get-inputdata

error() {
    echo "ERROR: $*" >&2
    exit 1
}

if [[ ${#tests[@]} -eq 0 ]]; then
    error "no tests given; usage: $0 TEST [TEST ...]"
fi

echo "== CIME machine"
# The images ship the e3sm-container machine, but it has to be enabled
# shellcheck source=/dev/null
source /projects/e3sm/cime/enable.sh
if [[ "${CIME_MACHINE:-}" != e3sm-container ]]; then
    error "CIME_MACHINE is '${CIME_MACHINE:-}', not e3sm-container"
fi

echo "== create_test --no-build ${tests[*]}"
rm -rf "$test_root"
mkdir -p "$test_root"
cd "$src_dir/cime/scripts"
./create_test "${tests[@]}" --no-build --test-id "$test_id" \
    --test-root "$test_root" --output-root "$test_root"

shopt -s nullglob
# Only directories: create_test also writes cs.status.$test_id and the like
test_dirs=("$test_root"/*."$test_id"/)
test_dirs=("${test_dirs[@]%/}")
if [[ ${#test_dirs[@]} -ne ${#tests[@]} ]]; then
    error "expected ${#tests[@]} test directories in $test_root, found ${#test_dirs[@]}"
fi

# A test that compares two cases creates the second one, in case2/, at the
# start of its build phase. Do only that part here, as the build would.
for test_dir in "${test_dirs[@]}"; do
    echo "== set up the second case, if any, of $(basename "$test_dir")"
    PYTHONPATH="$src_dir/cime:$src_dir/cime/CIME/Tools" python3 - "$test_dir" <<'EOF'
import sys

from standard_script_setup import *  # noqa: F403 (CIME's logging)
from CIME.case import Case
from CIME.utils import find_system_test

caseroot = sys.argv[1]
with Case(caseroot, read_only=False) as case:
    test = find_system_test(case.get_value("TESTCASE"), case)(case)
    if hasattr(test, "_setup_cases_if_not_yet_done"):
        test._setup_cases_if_not_yet_done()
        print(f"set up {test._get_caseroot2()}")
    else:
        print("no second case")
EOF
done

# preview_namelists writes the Buildconf/*.input_data_list files that
# check_input_data reads
case_dirs=()
for test_dir in "${test_dirs[@]}"; do
    case_dirs+=("$test_dir" "$test_dir"/case2/*)
done
for case_dir in "${case_dirs[@]}"; do
    echo "== check_input_data --download in $case_dir"
    cd "$case_dir"
    ./preview_namelists
    ./check_input_data --download
done

# The workflow keys the inputdata cache on this list
lists=()
for case_dir in "${case_dirs[@]}"; do
    lists+=("$case_dir"/Buildconf/*.input_data_list)
done
cat "${lists[@]}" | sort -u > "$HOME/e3sm_scratch/input_data_list"

rm -rf "$test_root"
