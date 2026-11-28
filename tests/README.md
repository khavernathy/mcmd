# MCMD regression tests

A small, dependency-free (Python 3.6+ standard library) suite that runs the
programs in `examples/` with shortened step counts and checks the results.

```bash
python3 tests/run_tests.py                 # quick tier: 25 cases, ~10 s
python3 tests/run_tests.py --tier full     # + large systems, OpenMP, CUDA (~15 s)
python3 tests/run_tests.py -k uvt -v       # select by name, show every check
python3 tests/run_tests.py -j 4            # parallel
bash src/compile.sh omp native --test      # build, then test that build
```

By default the suite tests `<repo>/mcmd`, falling back to `mcmd` on PATH;
use `--mcmd PATH` to choose. Optional features are detected from the binary,
so OpenMP and CUDA cases are skipped unless the build supports them.
Scratch directories go in `tests/_work/` and are kept only for failing cases
(or always with `--keep`).

## What is checked

MCMD seeds its random number generator from the clock, so trajectories differ
from run to run. The suite therefore separates two kinds of checks:

**Golden values** (`tests/reference.json`) are quantities that are
deterministic despite the random seed:

- step-0 energies from `thermo.dat` (total PE and its RD / ES / POL parts, N,
  density, and for MD the initial kinetic energy and temperature)
- single-point energies and dipole magnitudes
- steepest-descent optimizer energies (initial, final, step count)
- atom counts of built crystals and the number of fragments written

These are compared with a relative tolerance of 1e-6 (1e-5 for polarizable
cases), loose enough for `-O3`/`-Ofast`/`-march=native`/OpenMP builds to agree,
which they do.

**Invariants** hold for any random trajectory: clean exit and no `ERROR` lines,
finite numbers in `thermo.dat`, the expected number of output rows, constant N
in closed ensembles, energy conservation in NVE MD, monotone optimizer
energies, decreasing temperature under simulated annealing, varying volume in
NPT, zero potential energy for an empty uVT system, correct crystal-builder
atom counts, LAMMPS file sections, and so on.

## Result codes

| Code  | Meaning |
|-------|---------|
| PASS  | all checks passed |
| FAIL  | a check failed (exit status 1) |
| XFAIL | failed in a way that matches a documented known bug |
| XPASS | an expected failure passed: the bug may be fixed, so update `cases.py` |
| SKIP  | needs OpenMP or CUDA and the binary lacks it |

## Known issues the suite currently tracks

- **A-matrix freed with the wrong size (uVT + polarization).** At exit,
  `main.cpp` frees `3*total_atoms` rows of the Thole A-matrix, but the matrix
  was last sized for a different N if the final insert/delete was rejected.
  AddressSanitizer reports a heap-buffer-overflow; in normal builds it
  segfaults about half the time. Affects `monte_carlo/uvt`, `multisorb`,
  `half_A_matrix`, `write_xyz_traj`. Matched only when the crash comes right
  after "Freeing data structures...", so other crashes still FAIL.
- **Uninitialized PE in MD uVT with no molecules.** `molecular_dynamics/uvt`
  starts with zero movable molecules and reports potentials like 1e10 K.

## Comparing two builds with a fixed seed

`tests/compare_builds.py` runs two executables on the same cases with the
random seed pinned (Linux only: it preloads a small `time()` shim), and
compares every output file line by line:

```bash
python3 tests/compare_builds.py --base /path/to/old/mcmd --new ./mcmd --tier full -j 4
```

Use it when refactoring. A change that keeps the arithmetic identical gives
`IDENTICAL` everywhere when both binaries are built with `-O2` (no
fast-math). With `-Ofast` the compiler may reorder sums differently, so
expect `CLOSE` or `DIVERGED` (trajectories drift apart after a few steps);
then rely on `run_tests.py`.

## Adding a case or refreshing reference values

Add an entry to `CASES` in `tests/cases.py` (the docstring there lists the
fields, metrics and checks), then record its golden values:

```bash
python3 tests/run_tests.py --tier full -k my_case --update-reference
```

When a code change is *meant* to change results (a bug fix, a new default),
re-record with `--update-reference` and review the `git diff` of
`reference.json`. Otherwise, a golden mismatch means a regression.

For a seeded, bit-for-bit trajectory test, MCMD would need a `seed` input
option, which would be a worthwhile addition.
