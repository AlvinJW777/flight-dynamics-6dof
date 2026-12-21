# Architecture

How the package is put together, for anyone about to change it. For *why* each modelling
choice was made, see [`ASSUMPTIONS.md`](../ASSUMPTIONS.md); for the requirements each module
satisfies, [`SPECIFICATION.md`](../SPECIFICATION.md).

## Module map

Dependencies point downwards only. Nothing imports `api.py` except the package `__init__`.

```
api.py                  high-level facade: Case, analyse(), b747_fc2()        ── no physics
  │
  ├── trim.py           nonlinear trim solver (scipy.optimize.root)
  ├── analysis/linear.py numerical Jacobian, mode identification
  │
  ├── aerodynamics.py   linear-derivative aero model + propulsion
  ├── dynamics.py       6-DOF rigid-body equations, RK4 integrator
  ├── atmosphere.py     ISA, sea level to 20 km
  ├── frames.py         quaternions, DCMs, Euler angles, air data — from scratch
  │
  ├── aircraft/b747.py  CR-2144 data with page references
  └── units.py          the single boundary where imperial source units enter
```

## The state vector

Integration uses **13 states** with a quaternion, so there is no singularity anywhere in the
attitude space (`dynamics.py`):

| Index | Symbol | Meaning | Frame |
|---|---|---|---|
| 0–2 | `u, v, w` | velocity | body |
| 3–5 | `p, q, r` | angular rate | body |
| 6–9 | `q0, q1, q2, q3` | attitude quaternion, scalar first | NED → body |
| 10–12 | `x_n, y_e, z_d` | position | NED (z down) |

Use the `IDX_VEL`, `IDX_RATE`, `IDX_QUAT` and `IDX_POS` slices rather than literal indices.

Linearisation uses a **12-state Euler chart** instead (`analysis/linear.py`): the quaternion's
four components carry one norm constraint, so linearising in them produces a redundant
direction and a spurious zero eigenvalue. Euler angles are well conditioned at any trim far
from vertical pitch. The order is `[u, v, w, p, q, r, φ, θ, ψ, x_n, y_e, z_d]`, and the
decoupled blocks are `LONGITUDINAL = (u, w, q, θ)` and `LATERAL = (v, p, r, φ)`.

The chart is used **only** for taking derivatives. Integration always uses the quaternion.

## What `analyse()` does

```
Case ──► trim_straight_level()            solve u̇ = ẇ = q̇ = 0 for (α, elevator, throttle)
           │                               residual reaches ~1e-15
           ▼
         trimmed_derivative()             13-state derivative, controls frozen, density
           │                               frozen at the trim altitude
           ▼
         euler_derivative()               re-expressed in the 12-state Euler chart
           │
           ▼
         jacobian()                       central differences, step ε^(1/3) × state scale
           │
           ▼
         longitudinal_modes(A_lon)        short period, phugoid
         lateral_modes(A_lat)             dutch roll, roll subsidence, spiral
           │
           ▼
         Analysis ──► compare()           only against modes with a published reference
```

`tests/test_api.py` asserts this facade produces a state matrix bit-for-bit identical to
wiring the steps by hand, so the convenience layer can never drift from the evidence.

## Conventions

| | |
|---|---|
| Units | SI and radians everywhere inside the package. Source data enters through `units.py` only. |
| Quaternion | scalar-first `[q0, q1, q2, q3]`, Hamilton product, as Stevens & Lewis and Etkin & Reid |
| DCM | `C_bn` maps NED vectors into body axes |
| Euler | 3-2-1 (yaw, pitch, roll); for output and linearisation only, never integration |
| Derivatives | per radian, longitudinal rates normalised by c/2V, lateral by b/2V (CR-2144 App. A) |

## Where the evidence lives

| Claim | Test file |
|---|---|
| Unit conversions are exact | `test_units.py` |
| Rotations are correct | `test_frames.py` — checked against `scipy` as an independent reference |
| Rigid-body equations are correct | `test_dynamics.py` — energy and momentum conservation, RK4 order, intermediate-axis instability |
| Atmosphere matches ISA | `test_atmosphere.py` — against published ISA tables |
| Transcribed data is physically consistent | `test_b747_data.py` — lift balances weight, Mach reconciles with airspeed |
| Linearisation is right (**verification**) | `test_trim_and_modes.py` — state matrix vs CR-2144 Table IX-4 |
| Model matches the aircraft (**validation**) | `test_trim_and_modes.py` — modes vs CR-2144 Table IX-5 |
| Facade is faithful; textbook trends emerge | `test_api.py` |
| Examples run | `test_examples.py` |

## Adding to the package

See [`CONTRIBUTING.md`](../CONTRIBUTING.md#adding-an-aircraft-or-flight-condition) for the
checklist for a new aircraft. The short version: data with page references, a verification
target from a *different* table, a validation target if one exists, and tests in that order.
