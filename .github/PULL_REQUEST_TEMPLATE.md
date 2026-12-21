## What and why

<!-- What does this change, and why is it needed? Link the issue if there is one. -->

## Evidence

<!-- How do we know it is right? Name the independent reference: published data, an
analytical result, a physical invariant. "Tests pass" alone is not evidence of correctness. -->

## Checklist

- [ ] `pytest` passes locally
- [ ] `ruff check` and `ruff format --check` pass
- [ ] New physics is tested against something independent of the code, not against its own output
- [ ] `flightdyn` still prints the published validation table — or this PR explains why the numbers changed, and updates `README.md`, `VALIDATION.md` and `CHANGELOG.md` together
- [ ] Any new assumption or limitation is recorded in `ASSUMPTIONS.md`
- [ ] Any transcribed value carries a page or table reference
- [ ] `CHANGELOG.md` has an entry under *Unreleased*
