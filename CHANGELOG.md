# Changelog

All notable changes to MCMD are documented here. Versions follow
[semantic versioning](https://semver.org).

## [2.0.0] - 2026-11-28

A major release because the build entry point, the version string and the
repository layout changed. Simulation results are unchanged: with a fixed
random seed, every regression case gives bit-identical output to the
pre-release master (`36f5164`) in a strict-IEEE (`-O2`) build. Timings
below compare against that same code.

### Performance

| Workload (fixed seed, default `-Ofast` build) | before | 2.0.0 | Speedup |
|---|---|---|---|
| Optimization of NOTT-112 (bond finding) | 67 s | 1.2 s | ~55x |
| Tang-Toennies Monte Carlo | 7.0 s | 1.2 s | 5.6x |
| Flexible MOF + drug MD | 6.6 s | 2.5 s | 2.7x |
| Polarizable water MD | 3.3 s | 1.5 s | 2.2x |
| Multi-sorbate MD with Ewald | 7.9 s | 3.7 s | 2.1x |
| Polarizable uVT Monte Carlo | 21.6 s | 16.5 s | 1.3x |
| Ne in MPM-1-Br NVE MD | 0.42 s | 0.30 s | 1.4x |
| H2 in NOTT-112 NVT Monte Carlo | 8.1 s | 6.7 s | 1.2x |

- Bond, angle and dihedral detection uses hash sets instead of repeated
  linear scans, and skips pairs too far apart to bond before doing
  string-based element checks.
- Ewald real-space forces visit each pair once (not twice) and compute
  the k-space Gaussian and `sin(k.r)` once instead of three times.
- Polarization: the dipole/A-matrix contraction picks the half-matrix
  layout per 3x3 block instead of per element; dipole ranking is done once
  per solve with a stable sort instead of a bubble sort every iteration;
  only the diagonal blocks of the A matrix are cleared each step.
- Minimum-image distances use `lrint()` (same rounding as `rint()`, one
  instruction) and the pair loops hoist atom lookups.
- Coulomb and Lennard-Jones loops skip frozen-frozen molecule pairs and
  zero-charge atoms at the outer loop.
- Tang-Toennies damping builds the series incrementally instead of calling
  `pow()` and a recursive factorial.
- Radial distribution sampling collects matching atoms once instead of
  comparing atom names for every pair.
- Fixed a per-step memory leak of the k-vector table in MD when k-space
  Ewald is off.

### Build and installation

- `src/compile.sh` rewritten. It runs from any directory, reports compile
  failures (and keeps the previous binary), and puts `mcmd` on your PATH
  through a symlink in `~/.local/bin` (`--no-path`, `--unpath` and
  `--path-only` control this). New `asan` and `debug` variants, a `--test`
  option and a post-build smoke test. The `icpu` option works again, and
  OpenMP builds no longer hard-code `g++-4.9`.
- CMake: the version is set by `project()`; the broken git-count version
  definition was removed. `ctest` runs the regression suite.
- `mcmd` prints `VERSION NUMBER: 2.0.0` (previously the commit count `1152`).
  The version lives in `src/version.h`.

### Testing

- New regression suite in `tests/` (Python 3 standard library only): 38
  cases built from `examples/`, with golden values for deterministic
  quantities and physics invariants (energy conservation, constant N,
  monotone optimizer energy, ...). The quick tier takes about 10 s and the
  full tier about 15 s.
- `tests/compare_builds.py` runs two executables with the same fixed
  random seed and compares every output file, for checking refactors.
- GitHub Actions builds the serial, OpenMP and CMake variants and runs the
  suite on every push and pull request.

### Code style

- All C++/CUDA sources formatted with clang-format (`.clang-format` in the
  repository root). The formatting commit is listed in
  `.git-blame-ignore-revs`; run
  `git config blame.ignoreRevsFile .git-blame-ignore-revs` to skip it in
  `git blame`.
- Removed unused variables, the commented-out MPI stub in `main()` and the
  `src/scratch` file.

### Examples

- `examples/monte_carlo/npt` no longer uses the removed `rotate_prob`
  keyword, so it runs again.

### Known issues (unchanged from 1.2.0, tracked by the test suite)

- uVT runs with polarization can segfault at exit while freeing the
  polarization matrix.
- MD in the uVT ensemble reports an uninitialized potential energy when no
  movable molecules are present.

## [1.2.0] - 2021-04-20

Last release before this changelog was started.
