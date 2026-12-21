# Contributing to flightdyn

Thank you for considering it. Contributions of every size are welcome — a corrected
transcription, a clearer docstring, a new test, a new aircraft.

This project has one unusual standard, and it is worth reading before anything else.

## The standard: every number needs an outside reference

The value of this package is not that it computes eigenvalues — plenty of code does — but that
every result is checked against something *independent of the code that produced it*, and the
check lives in the test suite rather than being claimed in prose.

Two kinds of evidence are kept separate on purpose:

| | Question | Example in this repo |
|---|---|---|
| **Verification** | Did I implement the maths correctly? | The numerically linearised state matrix reproduces CR-2144 Table IX-4 |
| **Validation** | Does the model describe the real aircraft? | Computed modes match CR-2144 Table IX-5, a *different* table |

They fail differently. If verification fails, the code is wrong and the bad matrix element
points at the equation. If verification passes but validation misses, the code is fine and the
*model* is the limitation — that is a result, not a bug. `README.md` describes a real case where
keeping them apart located a missing set of Mach derivatives.

In practice this means:

- **Physics tests check invariants or external data, not stored outputs.** Conservation of
  energy and angular momentum, convergence order, published tables, textbook trends. A test
  that only asserts "the output is what it was yesterday" protects against change, not error.
- **Never compare against nothing.** If a mode has no published reference, it is reported as
  not validated. `Case.with_derivatives()` drops the reference for exactly this reason.
- **State limitations.** If your change has a cost or an assumption, add it to `ASSUMPTIONS.md`.
- **Cite data to the page.** Every value transcribed from a source carries a page or table
  reference, so anyone can check it in minutes.

## Development setup

```bash
git clone https://github.com/AlvinJW777/flight-dynamics-6dof.git
cd flight-dynamics-6dof
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
```

## Before opening a pull request

```bash
pytest                           # full suite, ~1 minute, includes the examples
pytest --cov                     # coverage; CI fails below the gate in pyproject.toml
ruff check src tests scripts examples
ruff format src tests scripts examples
```

CI runs the same commands on Python 3.10–3.15 across Linux, Windows and macOS, plus a job that
installs the oldest dependency versions the package claims to support.

If you change anything in `src/`, confirm that the headline numbers have not moved:

```bash
flightdyn
```

and compare with the validation table in `README.md`. If they *should* move — because you
fixed something — say so in the pull request and update the README, `VALIDATION.md` and
`CHANGELOG.md` together.

## Good first contributions

Issues labelled [`good first issue`](https://github.com/AlvinJW777/flight-dynamics-6dof/labels/good%20first%20issue)
are scoped to be completable without knowing the whole codebase. Transcription checks against
the CR-2144 page images are an excellent start: they need care rather than prior knowledge, and
they directly strengthen the evidence.

## Adding an aircraft or flight condition

The B-747 module, `src/flightdyn/aircraft/b747.py`, is the template. A new case needs:

1. **Source data with page references** — geometry, mass and inertia, and non-dimensional
   derivatives, in a module under `aircraft/`.
2. **A verification target from a different table than the inputs** — dimensional derivatives,
   or a published state matrix. Without one, the case can be added but must be labelled
   unverified.
3. **A validation target if one exists** — published mode data. Put it in `reference_modes`.
4. **A constructor** in `api.py` returning a `Case`, alongside `b747_fc2()`.
5. **Tests**, following `tests/test_b747_data.py` and `tests/test_trim_and_modes.py`:
   physical cross-checks on the transcribed data (lift balances weight; Mach reconciles with
   airspeed), then verification, then validation.

[`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) explains how the modules fit together.

## Commit messages

Explain *why*, not only what. The history of this repository is part of its evidence — a
reviewer should be able to read why a number changed.

## Releasing (maintainers)

1. Update the version in `pyproject.toml` and `CITATION.cff`, and move the `[Unreleased]`
   entries in `CHANGELOG.md` under the new version.
2. Commit, then tag: `git tag -a vX.Y.Z -m "flightdyn X.Y.Z"` and push the tag.
3. Publish a GitHub release from the tag. The release workflow builds, checks the tag matches
   the package version, publishes to PyPI and attaches the files to the release.

To rehearse, run the **Release** workflow manually from the Actions tab — that publishes to
TestPyPI only.

**One-time trusted-publishing setup.** On [pypi.org](https://pypi.org/manage/account/publishing/)
(and [test.pypi.org](https://test.pypi.org/manage/account/publishing/) for rehearsals), add a
pending trusted publisher with: owner `AlvinJW777`, repository `flight-dynamics-6dof`, workflow
`release.yml`, environment `pypi` (or `testpypi`). Then create matching environments under
*Settings → Environments* in the GitHub repository, ideally with a required reviewer on `pypi`.
No API token is created or stored.

## Code of conduct

Participation is governed by the [Code of Conduct](CODE_OF_CONDUCT.md).
