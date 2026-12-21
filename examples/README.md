# Examples

Each script runs from a clean install and writes its figure to `examples/output/`.

```bash
pip install "flightdyn[plot]"
python examples/01_validate_the_747.py
```

| Script | What it shows | Good for |
|---|---|---|
| [`01_validate_the_747.py`](01_validate_the_747.py) | Trims and linearises the 747, compares the modes with NASA's published values, and plots the poles | Seeing the headline result reproduced in a few lines |
| [`02_mode_time_histories.py`](02_mode_time_histories.py) | Integrates the full nonlinear equations after a nudge, so you can see the short period and phugoid as motions rather than eigenvalues | Building intuition for what the modes physically are |
| [`03_stability_derivative_sensitivity.py`](03_stability_derivative_sensitivity.py) | Sweeps `Cm_alpha` and `Cm_q` from 50% to 150% and re-analyses at each step | Understanding what the stability derivatives actually do |

All three are run by the test suite (`tests/test_examples.py`), so they cannot silently stop working.

A modified aircraft (example 3) is deliberately **not** compared with the NASA data — a 747
with a different `Cm_alpha` is not the aircraft that was measured.
