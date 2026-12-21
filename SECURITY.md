# Security Policy

## Scope

flightdyn is a numerical library with no network access, no file parsing of untrusted input,
and no execution of external code. Its realistic security surface is small: dependencies, the
release pipeline, and the integrity of published packages.

**A wrong number is not a security vulnerability** — please report it as a normal issue using
the *Validation discrepancy* template, where it can be discussed openly. Do note, though, that
this package is an educational and research model. It is not certified and must not be used
for flight-critical decisions.

## Supported versions

| Version | Supported |
|---|---|
| 0.1.x | ✅ |
| < 0.1 | ❌ (no earlier releases exist) |

## Reporting a vulnerability

Please **do not** open a public issue. Report privately through GitHub's
[security advisory form](https://github.com/AlvinJW777/flight-dynamics-6dof/security/advisories/new).

Include what you found, how to reproduce it, and the impact you expect. You can expect an
acknowledgement within seven days. Fixes are released as a patch version and credited in the
changelog unless you prefer otherwise.

## Supply chain

- Releases are published by GitHub Actions using PyPI
  [trusted publishing](https://docs.pypi.org/trusted-publishers/); no long-lived API token
  exists.
- Every GitHub Action in the workflows is pinned to a full commit SHA, kept current by
  Dependabot.
- Workflows are checked with [zizmor](https://docs.zizmor.sh/).
