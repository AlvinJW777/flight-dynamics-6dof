# Changelog

All notable changes to this project are documented here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html). While the version is `0.x`,
minor releases may change the public API; breaking changes will always be listed under
**Changed** with migration notes.

## [Unreleased]

## [0.1.0] — 2026-12-21

First public release. The physics, data and validation evidence are those developed and
published in the repository since August 2026; this release packages them for installation
and adds a high-level API.

### Added

- **High-level API.** `flightdyn.analyse(case)` trims, linearises and identifies modes in one
  call; `flightdyn.b747_fc2()` returns the NASA CR-2144 flight condition 2 case. A test asserts
  the resulting state matrix is bit-for-bit identical to the lower-level pipeline.
- **`Analysis.compare()` and `Analysis.summary()`**, which compare computed modes only against
  modes that have a published reference, and state explicitly which modes are not validated.
- **`Case.with_derivatives(**changes)`** for "what if" studies. It drops the published
  reference, because a modified aircraft is not the one that was measured.
- **Command-line entry point**: `flightdyn` (or `python -m flightdyn`) reproduces the headline
  validation — useful as an installation check.
- **Three examples** in `examples/`: reproducing the NASA comparison, mode time histories from
  the nonlinear model, and stability-derivative sensitivity. All run in the test suite.
- **New physics tests**: three textbook trends now emerge and are asserted, none programmed
  in — static stability raises short-period frequency, pitch damping raises short-period
  damping, weathercock stability raises dutch-roll frequency.
- **A test proving the one assumed B-747 input cannot reach a validated result**: doubling
  maximum thrust halves the trim throttle and leaves the state matrix and every eigenvalue
  unchanged to 1e-9.
- Continuous integration on Python 3.10–3.15 across Linux, Windows and macOS; an
  oldest-dependencies job; a coverage gate; a job that installs the built wheel into a clean
  environment and runs it.
- Release workflow using PyPI trusted publishing (no stored API token).
- `CITATION.cff`, contributing guide, code of conduct, security policy, roadmap, issue and
  pull-request templates, and `docs/ARCHITECTURE.md`.
- `py.typed` marker.

### Changed

- **`matplotlib` is now optional** (`pip install "flightdyn[plot]"`). Nothing in the library
  imports it; only the figure scripts and examples do.
- **Dependency floors raised to numpy ≥ 1.21.3 and scipy ≥ 1.7.2.** The previous floors
  (1.21, 1.7) had no Python 3.10 wheels and could only be installed by compiling from source.
  The new floors are tested in CI.
- B-747 thrust constants moved into `aircraft/b747.py` with their provenance recorded:
  incidence and moment arm are CR-2144 values; maximum thrust is a modelling assumption.
  They were previously duplicated across the tests and both figure scripts.

### Fixed

- README listed the phugoid period as 51 s. The model gives 49.7 s (2π / 0.12644 rad/s);
  every other period in that table already matched the code.
- Lint findings: unused imports and stale suppression comments. Reviewed by hand — none of
  the unused names in the tests concealed a missing assertion.

### Verified unchanged

A full-precision snapshot of the trim state, trim controls, the 12×12 state matrix and all
five eigenvalues was taken before any of the above and compared after every change. It is
byte-identical. No scientific result in this repository moved.

[Unreleased]: https://github.com/AlvinJW777/flight-dynamics-6dof/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/AlvinJW777/flight-dynamics-6dof/releases/tag/v0.1.0
