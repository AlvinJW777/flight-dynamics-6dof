"""Example 3 - What do the stability derivatives actually do?

The usual shorthand is that Cm_alpha sets the short-period frequency and Cm_q
sets its damping. This example varies each derivative from 50% to 150% of the
published 747 value, re-trimming, re-linearising and re-analysing at every step.

What it shows is slightly richer than the shorthand, and worth noticing:

* More static stability (Cm_alpha more negative) raises the frequency, and
  *lowers* the damping ratio, because the same damping is now spread over a
  faster oscillation.
* More pitch damping (Cm_q more negative) raises the damping ratio, and also
  raises the frequency a little.

Both follow from the short-period approximation, whose characteristic equation
couples the two derivatives:

    omega_n^2  ~=  Z_alpha * M_q / V  -  M_alpha
    2 zeta omega_n  ~=  -(M_q + M_alphadot + Z_alpha / V)

Nothing about these trends is programmed in. They emerge from the full
six-degree-of-freedom equations of motion, which makes this a physics check as
well as a demonstration (the monotonic trends are asserted in tests/test_api.py).

Modified aircraft are deliberately *not* compared with the NASA data: a 747 with
a different Cm_alpha is not the aircraft NASA measured. ``with_derivatives``
drops the published reference for exactly that reason.

    pip install "flightdyn[plot]"
    python examples/03_stability_derivative_sensitivity.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import flightdyn as fd

OUT = Path(__file__).parent / "output"

base = fd.b747_fc2()
scales = np.linspace(0.5, 1.5, 11)

studies = {
    "Cm_alpha": "static stability (pitch stiffness)",
    "Cm_q": "pitch damping",
}

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharex=True)
for name, meaning in studies.items():
    nominal = getattr(base.model.lon, name)
    omega, zeta = [], []
    for k in scales:
        sp = fd.analyse(base.with_derivatives(**{name: k * nominal})).modes["short_period"]
        omega.append(sp.omega_n)
        zeta.append(sp.zeta)

    print(f"{name} ({meaning}), nominal {nominal:+.2f} /rad")
    print(f"  {'scale':>6} {'omega_n (rad/s)':>16} {'zeta':>8}")
    for k, w, z in zip(scales[::5], omega[::5], zeta[::5], strict=True):
        print(f"  {k:>6.1f} {w:>16.4f} {z:>8.4f}")

    axes[0].plot(scales, omega, "o-", label=f"vary {name}")
    axes[1].plot(scales, zeta, "o-", label=f"vary {name}")

axes[0].set(xlabel="derivative / published value", ylabel="short-period ωₙ (rad/s)")
axes[1].set(xlabel="derivative / published value", ylabel="short-period ζ")
for ax in axes:
    ax.axvline(1.0, color="0.5", ls="--", lw=1)
    ax.grid(alpha=0.3)
    ax.legend()
fig.suptitle("Boeing 747, F/C 2 — short-period sensitivity to two pitching-moment derivatives")
fig.tight_layout()

OUT.mkdir(exist_ok=True)
fig.savefig(OUT / "03_sensitivity.png", dpi=130)
print(f"\nwrote {OUT / '03_sensitivity.png'}")
