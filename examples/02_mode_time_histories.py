"""Example 2 - What the longitudinal modes actually look like.

An eigenvalue is a compact description of a motion. This example shows the
motion itself: it nudges the trimmed 747 and integrates the full nonlinear
equations of motion, not the linear model.

* A pitch-rate kick excites the **short period**: a fast, well-damped oscillation
  in angle of attack lasting a few seconds, at almost constant speed. Angle of
  attack is the variable to watch: the kick also nudges pitch attitude into the
  phugoid, but the phugoid barely changes angle of attack.
* A speed increase excites the **phugoid**: a slow exchange of height and speed
  with a period of nearly a minute, so lightly damped it persists for many cycles.

The two timescales differ by roughly a factor of six, which is why pilots
correct the first by reflex and the second by deliberate thought.

    pip install "flightdyn[plot]"
    python examples/02_mode_time_histories.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import flightdyn as fd
from flightdyn.dynamics import IDX_POS, IDX_RATE, IDX_VEL, propagate
from flightdyn.frames import airdata
from flightdyn.trim import trimmed_derivative

OUT = Path(__file__).parent / "output"

case = fd.b747_fc2()
result = fd.analyse(case)
trim = result.trim
# The nonlinear derivative with controls frozen at their trim values.
f = trimmed_derivative(case.model, case.body, case.altitude_m, trim.controls)

# --- short period: a 2 deg/s pitch-rate kick, 30 s -------------------------------
x0 = trim.state.copy()
x0[IDX_RATE.start + 1] += np.radians(2.0)  # q, the pitch rate
dt = 0.01
sp = propagate(f, x0, dt=dt, n_steps=3000)
t_sp = np.arange(len(sp)) * dt
alpha_trim = airdata(trim.state[IDX_VEL])[1]
alpha = np.degrees([airdata(s[IDX_VEL])[1] - alpha_trim for s in sp])

# --- phugoid: a 3% speed increase, 10 minutes ------------------------------------
x0 = trim.state.copy()
x0[IDX_VEL] *= 1.03
dt = 0.05
ph = propagate(f, x0, dt=dt, n_steps=12000)
t_ph = np.arange(len(ph)) * dt
# Measured from the *trim* speed, so the oscillation is centred on zero.
speed = np.linalg.norm(ph[:, IDX_VEL], axis=1) - case.airspeed_m_s
height = -ph[:, IDX_POS.start + 2]  # position is NED, so height is -z_d
# With throttle frozen, the 3% excess kinetic energy ends up as height:
# (V1^2 - V0^2) / 2g.
v0, v1 = case.airspeed_m_s, 1.03 * case.airspeed_m_s
print(f"energy-equivalent height gain: {(v1**2 - v0**2) / (2 * 9.80665):.1f} m")

spm, phm = result.modes["short_period"], result.modes["phugoid"]
print(f"short period: T = {spm.period_s:.1f} s, zeta = {spm.zeta:.3f}")
print(f"phugoid:      T = {phm.period_s:.1f} s, zeta = {phm.zeta:.4f}")
print(f"ratio of periods: {phm.period_s / spm.period_s:.1f}")

fig, axes = plt.subplots(3, 1, figsize=(8, 8))
axes[0].plot(t_sp, alpha)
axes[0].set(title=f"Short period (T = {spm.period_s:.1f} s)", xlabel="time (s)", ylabel="Δα (deg)")
axes[1].plot(t_ph, speed, color="tab:red")
axes[1].axhline(0, color="0.5", lw=0.8)
axes[1].set(title=f"Phugoid (T = {phm.period_s:.0f} s)", ylabel="speed − trim (m/s)")
axes[2].plot(t_ph, height - height[0], color="tab:green")
axes[2].set(xlabel="time (s)", ylabel="Δ height (m)")
for ax in axes:
    ax.grid(alpha=0.3)
fig.tight_layout()

OUT.mkdir(exist_ok=True)
fig.savefig(OUT / "02_mode_time_histories.png", dpi=130)
print(f"wrote {OUT / '02_mode_time_histories.png'}")
