"""Example 1 - Reproduce the headline validation in a few lines.

Trims a Boeing 747 on approach (NASA CR-2144, flight condition 2), linearises
the nonlinear six-degree-of-freedom model about that trim, and compares the
computed longitudinal modes with the values NASA published in 1972.

    pip install "flightdyn[plot]"
    python examples/01_validate_the_747.py

Writes examples/output/01_pole_map.png.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # write files; never open a window
import matplotlib.pyplot as plt

import flightdyn as fd

OUT = Path(__file__).parent / "output"

result = fd.analyse(fd.b747_fc2())
print(result.summary())

# --- pole map: computed eigenvalues against the published modes ----------------
fig, ax = plt.subplots(figsize=(7, 5))
for key, colour in (("short_period", "tab:blue"), ("phugoid", "tab:red")):
    e = result.modes[key].eigenvalue
    ax.plot([e.real] * 2, [e.imag, -e.imag], "o", color=colour, ms=9, label=f"{key} (computed)")

    # A published mode (zeta, omega_n) is a pole pair at -zeta*w +/- j*w*sqrt(1-zeta^2).
    ref = result.case.reference_modes[key]
    s = -ref.zeta * ref.omega_n_rad_s
    w = ref.omega_n_rad_s * math.sqrt(1 - ref.zeta**2)
    ax.plot([s, s], [w, -w], "x", color=colour, ms=11, mew=2, label=f"{key} (CR-2144)")

ax.axhline(0, color="0.6", lw=0.8)
ax.axvline(0, color="0.6", lw=0.8)
ax.set(xlabel="real part (1/s)", ylabel="imaginary part (rad/s)", title="Longitudinal poles vs NASA CR-2144")
ax.grid(alpha=0.3)
ax.legend(fontsize=8)

OUT.mkdir(exist_ok=True)
fig.savefig(OUT / "01_pole_map.png", dpi=130, bbox_inches="tight")
print(f"\nwrote {OUT / '01_pole_map.png'}")
