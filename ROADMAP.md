# Roadmap

What exists today, and what is planned for roughly the next six months (January – June 2027).

**Planned items are intentions, not commitments.** This is maintained by one person alongside a
full-time job, so the order matters more than the dates. Anything here is open for discussion —
and for contribution — in the issue tracker.

## Implemented (v0.1.0)

- Nonlinear 6-DOF rigid-body equations with quaternion attitude; RK4 integration
- ISA atmosphere to 20 km
- Linear-derivative aerodynamics including Mach terms; simple propulsion
- Nonlinear trim for straight and level flight, residual at machine precision
- Numerical linearisation in an Euler chart, perturbation size justified and tested
- Identification of all five classical modes
- Boeing 747, NASA CR-2144 flight condition 2: **verified** (state matrix vs Table IX-4) and
  **validated** for the longitudinal modes (vs Table IX-5)
- High-level API, command-line entry point, three examples
- CI on Python 3.10–3.15 across three operating systems; trusted-publishing release pipeline

## Planned

### 1. Close the existing validation gaps — first priority

The most valuable work is strengthening evidence that already exists rather than adding scope.

- **Validate the lateral modes.** Dutch roll, roll subsidence and spiral are currently checked
  for physical character only, because CR-2144's lateral transfer-function factors were never
  transcribed. They are in CR-2144 Tables IX-9 (aileron) and IX-10 (rudder), printed pages
  235–236, PDF pages 239–240. The transfer-function *denominator* is the lateral characteristic
  polynomial, so its factors are the published lateral modes; the two tables share it, which
  gives a built-in check on the transcription. Doing this turns three unvalidated modes into
  validated ones.
- **Record the page reference for the thrust incidence and moment arm**, the two CR-2144 values
  in the package that do not yet cite a page.
- **Add flight condition 1** as a second B-747 case. Its longitudinal derivatives and published
  modes are already transcribed; it needs a longitudinal-only `Case` (it has no lateral set).

### 2. Control inputs and transfer functions

- **Control matrix B** by numerical linearisation with respect to elevator, aileron, rudder and
  throttle, alongside the existing state matrix A.
- **Transfer functions and step responses** from (A, B), and comparison with CR-2144's published
  transfer-function numerators where they exist — a further validation target.
- **Export to [python-control](https://python-control.readthedocs.io/)** as a `StateSpace` object,
  so the model can be used directly for control-system design exercises.

### 3. Stability and handling-qualities analysis

- **Handling-qualities criteria**: short-period frequency against the control anticipation
  parameter (CAP) boundaries of MIL-STD-1797, and mode damping against the level 1/2/3 limits.
  A standard course topic that currently needs hand calculation.
- **Trim at other conditions**: steady turns and climbs, not only straight and level flight.

### 4. More aircraft

CR-2144 documents ten aircraft in the same format as the 747 (Table I-1): the NT-33A, F-104A,
F-4C, X-15, HL-10, Lockheed JetStar, Convair 880M, C-5A and XB-70A. Each additional aircraft is a self-contained contribution that follows
the checklist in `CONTRIBUTING.md`, which makes this a natural route for outside contributors.

### 5. Numerical robustness

- **Complex-step derivatives** as an alternative to central differences, giving Jacobians
  accurate to machine precision without a step-size trade-off — and a second, independent check
  on the current linearisation.
- **Adaptive integration** as an option for long simulations, keeping fixed-step RK4 as the
  default for reproducibility.

### 6. Documentation and teaching

- A documentation site with an API reference, built from the existing docstrings.
- Jupyter notebook tutorials built from the examples, suitable for a flight-mechanics lab.
- Generating the interactive 3D visualiser from any `Analysis`, not only the 747.

## Not planned

Stated so expectations are clear:

- **Nonlinear aerodynamics or post-stall modelling.** The source data is derivatives, not
  tables; extrapolating them would be false precision.
- **Flight-control certification or real-time simulation.** This is an educational and
  research model and is not certified for flight-critical use.
