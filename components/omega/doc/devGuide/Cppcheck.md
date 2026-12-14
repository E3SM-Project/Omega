(omega-dev-cppcheck)=

# Static Analysis with cppcheck

[cppcheck](https://cppcheck.sourceforge.io/) looks for bugs in C++ code, such
as null-pointer dereferences, uninitialized members and logic errors, and for
code that copies objects needlessly. It runs as a `pre-commit` hook on every
commit and in CI, on the C++ files that changed under `components/omega/src`
and `components/omega/test` (see {ref}`omega-dev-linting`).

## Running cppcheck

The hook uses the `cppcheck` on your path, which must be the release pinned in
`components/omega/pixi.toml`, because each release finds different things. It
is part of the development environment (see {ref}`omega-dev-env`), so commit
from a shell where that environment is active. If another `cppcheck` is found,
the hook fails and says how to fix it.

To check particular files (with paths from the top of the repository), or all
of Omega:
```bash
pre-commit run cppcheck --files components/omega/src/ocn/Tendencies.cpp
pre-commit run cppcheck --all-files
```
A file takes a second or two, and all of Omega a minute or so on a machine
with several cores. The hook runs
`components/omega/lint/run_cppcheck.py`, which you can also run directly on
one or more files.

## How Omega is analyzed

cppcheck analyzes each file on its own, with Omega's `src/` directories as
include paths. It does not read Kokkos or other third-party headers, so
`components/omega/lint/cppcheck.cfg` tells it what Kokkos macros such as
`KOKKOS_LAMBDA` and `KOKKOS_FUNCTION` expand to. If code uses a Kokkos macro
that the file does not define yet, cppcheck may report a syntax error. Add the
macro to `cppcheck.cfg` in that case.

Only the Serial, double-precision configuration with the default memory layout
is analyzed. Code that is compiled only for GPUs or only with
`OMEGA_SINGLE_PRECISION` is not checked.

The hook enables cppcheck's error, warning and performance checks.
`components/omega/lint/cppcheck-suppressions.txt` lists the checks that are
turned off for all of Omega, or for all of its tests, with the reason for
each.

## Handling findings

Each finding gives the file, line, a message and the name of the check in
square brackets, for example `[nullPointerRedundantCheck]`. Fix the code if
you can. Most findings are real problems, or show code that is harder to
follow than it needs to be.

- `uninitMemberVar`, `uninitMemberVarNoCtor`: give the member a default
  initializer in its declaration, such as `bool Enabled{};` or
  `Real Coeff = 0.0_Real;`.
- `passedByValue`: pass strings, vectors, `Config` and the time manager types
  by `const` reference. Kokkos Views are cheap to copy and are not reported.
- `returnByReference`: return a member that is a string, vector or time type by
  `const` reference from a getter.
- `nullPointerRedundantCheck`: a pointer is checked for null after it has
  already been used, or used after a check whose failure is only logged. Check
  it before the first use and abort with `ABORT_ERROR` or `OMEGA_REQUIRE` if it
  is null.

`OMEGA::Error::abort()` is declared `[[noreturn]]`, so cppcheck knows that code
after `ABORT_ERROR`, `OMEGA_REQUIRE` and `CHECK_ERROR_ABORT` is reached only when
the check passed. Use these macros rather than logging an error and
continuing.

If a finding is a false positive, or the code is right as it is, suppress that
check on that line and say why on the same or the preceding line:
```c++
   // cppcheck takes a literal false passed as ExpectVal for a null pointer
   // cppcheck-suppress ctunullpointer
   if (TestVal != ExpectVal) {
```
A `cppcheck-suppress` comment applies to the next line of code, or to its own
line if it follows code. Always name the check: reviewers can then see exactly
what is being ignored. Turn a check off in `cppcheck-suppressions.txt` only if
it is noisy across the whole code base, and discuss that in the pull request.

## Updating cppcheck

cppcheck is updated on purpose, by changing its pin in
`components/omega/pixi.toml`. New releases usually report new findings, so the
same pull request fixes or suppresses them, so that
`pre-commit run cppcheck --all-files` stays clean on `develop`.
