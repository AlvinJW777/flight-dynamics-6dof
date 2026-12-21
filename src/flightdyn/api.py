"""High-level entry point: a flight case in, a trimmed and linearised analysis out.

The lower-level modules stay the source of truth and remain fully public. This
module only removes the boilerplate of wiring them together, so that reproducing
the published results takes three lines rather than twelve imports::

    import flightdyn as fd

    result = fd.analyse(fd.b747_fc2())
    print(result.summary())

Nothing here adds physics. :func:`analyse` performs exactly the sequence the test
suite and the README figures use — trim, freeze controls, linearise numerically in
an Euler chart, split longitudinal from lateral, identify modes — and the tests
check that it reproduces those numbers to the last bit.
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np

from .aerodynamics import AeroModel, Propulsion
from .aircraft import b747
from .aircraft.b747 import Mode
from .analysis.linear import (
    LATERAL,
    LONGITUDINAL,
    ModeEstimate,
    euler_derivative,
    jacobian,
    lateral_modes,
    longitudinal_modes,
    quat_state_to_euler,
    submatrix,
)
from .atmosphere import isa
from .dynamics import RigidBody
from .trim import TrimResult, trim_straight_level, trimmed_derivative
from .units import ft_to_m, lbf_to_n

__all__ = ["Analysis", "Case", "Comparison", "analyse", "b747_fc2"]


@dataclass(frozen=True)
class Case:
    """Everything needed to trim and linearise one aircraft at one flight condition.

    ``reference_modes`` holds *published* mode data to compare against, keyed by
    the names :func:`analyse` produces (``short_period``, ``phugoid``,
    ``dutch_roll``, ``roll_subsidence``, ``spiral``). Leave it empty when no
    reference exists — the analysis still runs, it just has nothing to validate
    against, and says so.
    """

    name: str
    model: AeroModel
    body: RigidBody
    airspeed_m_s: float
    altitude_m: float
    reference_modes: Mapping[str, Mode] = field(default_factory=dict)
    reference_source: str = ""

    def with_derivatives(self, **changes: float) -> Case:
        """The same aircraft and flight condition with some derivatives changed.

        Any field of the longitudinal or lateral derivative sets may be given, for
        example ``case.with_derivatives(Cm_alpha=-1.6, Cm_q=-25.0)``. Unknown names
        raise ``TypeError`` rather than being silently ignored.

        The published reference is **dropped**: a modified aircraft is not the one
        that was measured, so comparing it against the original data would be
        manufactured validation. The trim incidence used to back out the
        zero-incidence intercepts is kept, so the expansion point is unchanged.
        """
        m = self.model
        lon_fields = {f.name for f in dataclasses.fields(m.lon)}
        lat_fields = {f.name for f in dataclasses.fields(m.lat)}
        unknown = set(changes) - lon_fields - lat_fields
        if unknown:
            raise TypeError(f"not a derivative of this model: {', '.join(sorted(unknown))}")

        lon = dataclasses.replace(m.lon, **{k: v for k, v in changes.items() if k in lon_fields})
        lat = dataclasses.replace(m.lat, **{k: v for k, v in changes.items() if k in lat_fields})
        model = AeroModel(
            m.geom,
            lon,
            lat,
            m.alpha_trim,
            m.prop,
            mach_trim=m.mach_trim,
            speed_of_sound_m_s=m.a_sound,
            warn_outside_envelope=m.warn,
        )
        label = ", ".join(f"{k}={v:g}" for k, v in changes.items())
        return dataclasses.replace(
            self,
            name=f"{self.name} [modified: {label}]",
            model=model,
            reference_modes={},
            reference_source="",
        )


@dataclass(frozen=True)
class Comparison:
    """One computed quantity set against its published value."""

    mode: str
    quantity: str
    computed: float
    reference: float

    @property
    def relative_error(self) -> float:
        """Signed fractional difference, (computed - reference) / reference."""
        return (self.computed - self.reference) / self.reference


@dataclass(frozen=True)
class Analysis:
    """A trimmed, linearised flight case and its modes.

    ``A`` is the 12x12 state matrix in the Euler chart, ordered
    ``[u, v, w, p, q, r, phi, theta, psi, x_n, y_e, z_d]``. Mode identification
    uses the decoupled 4x4 blocks below; position never enters them because, on a
    flat non-rotating Earth, it does not feed back into the dynamics.
    """

    case: Case
    trim: TrimResult
    A: np.ndarray
    modes: dict[str, ModeEstimate]

    @property
    def A_longitudinal(self) -> np.ndarray:
        """4x4 longitudinal block over ``[u, w, q, theta]``."""
        return submatrix(self.A, LONGITUDINAL)

    @property
    def A_lateral(self) -> np.ndarray:
        """4x4 lateral block over ``[v, p, r, phi]``."""
        return submatrix(self.A, LATERAL)

    def compare(self) -> list[Comparison]:
        """Computed damping ratio and natural frequency against every published mode.

        Only modes with a published reference appear. For the B-747 at F/C 2 that
        is the longitudinal pair: CR-2144's lateral transfer functions were not
        transcribed, so the lateral modes are deliberately absent rather than
        compared against nothing.
        """
        rows: list[Comparison] = []
        for key, ref in self.case.reference_modes.items():
            if key not in self.modes:
                continue
            m = self.modes[key]
            rows.append(Comparison(key, "zeta", m.zeta, ref.zeta))
            rows.append(Comparison(key, "omega_n", m.omega_n, ref.omega_n_rad_s))
        return rows

    def summary(self) -> str:
        """Human-readable report: trim, validation table, then every mode."""
        lines = [self.case.name, "=" * len(self.case.name), "", self.trim.summary(), ""]

        rows = self.compare()
        if rows:
            src = f" ({self.case.reference_source})" if self.case.reference_source else ""
            lines.append(f"Validation against published data{src}")
            lines.append(f"  {'mode':<16}{'':<9}{'computed':>10}{'published':>11}{'diff':>9}")
            for r in rows:
                label = r.mode.replace("_", " ") if r.quantity == "zeta" else ""
                lines.append(
                    f"  {label:<16}{r.quantity:<9}{r.computed:>10.4f}{r.reference:>11.4f}"
                    f"{100 * r.relative_error:>+8.1f}%"
                )
            lines.append("")
        else:
            lines.append("No published reference supplied - nothing to validate against.")
            lines.append("")

        lines.append("All modes")
        lines.extend(f"  {m}" for m in self.modes.values())
        unchecked = [k for k in self.modes if k not in self.case.reference_modes]
        if rows and unchecked:
            lines.append("")
            lines.append(
                "  Not validated (no published reference): "
                + ", ".join(k.replace("_", " ") for k in unchecked)
            )
        return "\n".join(lines)


def analyse(case: Case) -> Analysis:
    """Trim a case, linearise about the trim, and identify its modes.

    Raises ``RuntimeError`` if trim does not converge, because linearising about a
    point that is not an equilibrium produces a matrix that looks plausible and
    means nothing.
    """
    tr = trim_straight_level(case.model, case.body, case.airspeed_m_s, case.altitude_m)
    if not tr.converged:
        raise RuntimeError(f"{case.name}: trim did not converge - {tr.summary()} ({tr.message})")

    d13 = trimmed_derivative(case.model, case.body, case.altitude_m, tr.controls)
    A = jacobian(euler_derivative(d13), quat_state_to_euler(tr.state))
    modes = {**longitudinal_modes(submatrix(A, LONGITUDINAL)), **lateral_modes(submatrix(A, LATERAL))}
    return Analysis(case=case, trim=tr, A=A, modes=modes)


def b747_fc2(max_thrust_lbf: float = b747.FC2_THRUST_MAX_LBF) -> Case:
    """Boeing 747-100, NASA CR-2144 flight condition 2: power approach, sea level, 165 KTAS.

    The case behind every validated result in this repository. ``max_thrust_lbf``
    is exposed because it is the one input that is an assumption rather than
    CR-2144 data; it changes the trim throttle setting and nothing else.
    """
    propulsion = Propulsion(
        max_thrust_n=lbf_to_n(max_thrust_lbf),
        incidence_rad=math.radians(b747.FC2_THRUST_INCIDENCE_DEG),
        moment_arm_m=ft_to_m(b747.FC2_THRUST_ARM_FT),
    )
    model = AeroModel(
        b747.GEOMETRY,
        b747.FC2_LONGITUDINAL,
        b747.FC2_LATERAL,
        b747.FC2.alpha_trim_rad,
        propulsion,
        mach_trim=b747.FC2.mach,
        speed_of_sound_m_s=isa(b747.FC2.altitude_m).speed_of_sound_m_s,
    )
    return Case(
        name="Boeing 747-100, NASA CR-2144 F/C 2 (power approach, sea level, 165 KTAS)",
        model=model,
        body=b747.FC2_BODY,
        airspeed_m_s=b747.FC2.true_airspeed_m_s,
        altitude_m=b747.FC2.altitude_m,
        reference_modes=dict(b747.FC2_MODES),
        reference_source="NASA CR-2144 Table IX-5",
    )
