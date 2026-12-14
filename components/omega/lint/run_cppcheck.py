#!/usr/bin/env python3
"""
Run cppcheck on Omega C++ files, as the cppcheck pre-commit hook does.

Usage: run_cppcheck.py FILE [FILE ...]

The cppcheck found on the path must be the release pinned in
components/omega/pixi.toml, since cppcheck's findings change between
releases. The checks, Kokkos macro definitions and suppressions are set
here and in cppcheck.cfg and cppcheck-suppressions.txt in this directory.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

LINT_DIR = Path(__file__).resolve().parent
OMEGA_DIR = LINT_DIR.parent

# The configuration Omega is analyzed in: the Serial backend, double
# precision and the default memory layout
DEFINES = ["OMEGA_ARCH=SERIAL", "OMEGA_ENABLE_SERIAL", "OMEGA_LAYOUT_RIGHT"]


def pinned_version():
    """Return the cppcheck version requirement from pixi.toml."""
    text = (OMEGA_DIR / "pixi.toml").read_text()
    match = re.search(r'^cppcheck\s*=\s*"([^"]+)"', text, re.MULTILINE)
    if match is None:
        sys.exit("run_cppcheck.py: no cppcheck pin found in pixi.toml")
    return match.group(1)


def check_version(cppcheck, requirement):
    """Exit with instructions unless cppcheck matches the pinned release."""
    lower = re.match(r">=\s*(\d+)\.(\d+)", requirement)
    if lower is None:
        sys.exit(
            f'run_cppcheck.py: cannot parse the cppcheck pin "{requirement}"'
        )
    expected = (int(lower.group(1)), int(lower.group(2)))
    output = subprocess.run(
        [cppcheck, "--version"], capture_output=True, text=True, check=False
    ).stdout
    found = re.search(r"(\d+)\.(\d+)", output)
    if found is None or (int(found.group(1)), int(found.group(2))) != expected:
        version = output.strip() or "an unknown version"
        sys.exit(
            f"{version} was found at {cppcheck}, but Omega pins cppcheck "
            f"{requirement} in components/omega/pixi.toml.\n"
            "Run pre-commit from the Omega pixi environment, for example:\n"
            "  cd components/omega\n"
            "  pixi install\n"
            "  pixi run pre-commit run --files <files>\n"
            'or activate it with "pixi shell" before committing.'
        )


def main():
    files = sys.argv[1:]
    if not files:
        return 0

    cppcheck = shutil.which("cppcheck")
    if cppcheck is None:
        sys.exit(
            "cppcheck was not found. Run pre-commit from the Omega pixi "
            'environment ("pixi shell" in components/omega).'
        )
    check_version(cppcheck, pinned_version())

    include_dirs = sorted(
        str(path) for path in (OMEGA_DIR / "src").rglob("*") if path.is_dir()
    )
    args = [
        cppcheck,
        "--enable=warning,performance",
        "--std=c++17",
        "--language=c++",
        "--inline-suppr",
        f"--library={LINT_DIR / 'cppcheck.cfg'}",
        f"--suppressions-list={LINT_DIR / 'cppcheck-suppressions.txt'}",
        "--error-exitcode=1",
        "--quiet",
        "--template={file}:{line}:{column}: {severity}: {message} [{id}]\\n"
        "{code}",
        f"-I{OMEGA_DIR / 'src'}",
    ]
    args.extend(f"-I{path}" for path in include_dirs)
    args.extend(f"-D{define}" for define in DEFINES)
    args.extend(files)
    return subprocess.run(args, check=False).returncode


if __name__ == "__main__":
    sys.exit(main())
