"""The high-level API: it must add convenience and nothing else.

The strongest test here is the first: :func:`flightdyn.analyse` must reproduce the
hand-wired pipeline used by the rest of the suite *exactly* — same floating-point
operations, same bits. A facade that drifted from the code it wraps would quietly
detach the README's numbers from the evidence behind them.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

import flightdyn as fd
from flightdyn.__main__ import main
from flightdyn.aerodynamics import AeroModel, Propulsion
from flightdyn.aircraft import b747
from flightdyn.analysis.linear import euler_derivative, jacobian, quat_state_to_euler
from flightdyn.atmosphere import isa
from flightdyn.trim import TrimResult, trim_straight_level, trimmed_derivative
from flightdyn.units import ft_to_m, lbf_to_n


@pytest.fixture(scope="module")
def result() -> fd.Analysis:
    return fd.analyse(fd.b747_fc2())


def _hand_wired_A() -> np.ndarray:
    """The pipeline exactly as test_trim_and_modes.py and the figure scripts build it."""
    prop = Propulsion(lbf_to_n(4 * 46000.0), math.radians(2.5), ft_to_m(10.0))
    model = AeroModel(
        b747.GEOMETRY,
        b747.FC2_LONGITUDINAL,
        b747.FC2_LATERAL,
        b747.FC2.alpha_trim_rad,
        prop,
        mach_trim=b747.FC2.mach,
        speed_of_sound_m_s=isa(b747.FC2.altitude_m).speed_of_sound_m_s,
    )
    tr = trim_straight_level(model, b747.FC2_BODY, b747.FC2.true_airspeed_m_s, b747.FC2.altitude_m)
    d13 = trimmed_derivative(model, b747.FC2_BODY, b747.FC2.altitude_m, tr.controls)
    return jacobian(euler_derivative(d13), quat_state_to_euler(tr.state))


class TestFacadeIsFaithful:
    def test_reproduces_the_hand_wired_pipeline_bit_for_bit(self, result):
        assert np.array_equal(result.A, _hand_wired_A()), "the facade must not change a single bit"

    def test_propulsion_constants_match_the_values_previously_hard_coded(self):
        # They used to be duplicated in the tests and both figure scripts.
        assert b747.FC2_THRUST_MAX_LBF == 4 * 46000.0
        assert b747.FC2_THRUST_INCIDENCE_DEG == 2.5
        assert b747.FC2_THRUST_ARM_FT == 10.0

    def test_trim_is_at_machine_precision(self, result):
        assert result.trim.converged
        assert result.trim.max_residual < 1e-12

    def test_matrix_shapes(self, result):
        assert result.A.shape == (12, 12)
        assert result.A_longitudinal.shape == (4, 4)
        assert result.A_lateral.shape == (4, 4)


class TestValidationTable:
    """The numbers published in the README, recomputed through the public API."""

    @pytest.mark.parametrize(
        ("mode", "quantity", "computed", "published"),
        [
            ("short_period", "zeta", 0.5906, 0.629),
            ("short_period", "omega_n", 0.8923, 0.910),
            ("phugoid", "zeta", 0.0168, 0.0228),
            ("phugoid", "omega_n", 0.1265, 0.127),
        ],
    )
    def test_readme_values(self, result, mode, quantity, computed, published):
        row = next(r for r in result.compare() if r.mode == mode and r.quantity == quantity)
        assert row.computed == pytest.approx(computed, abs=5e-5)
        assert row.reference == published

    def test_only_published_modes_are_compared(self, result):
        """Lateral modes have no transcribed reference, so they must not appear —
        comparing them against nothing would manufacture validation."""
        assert {r.mode for r in result.compare()} == {"short_period", "phugoid"}

    def test_summary_says_what_was_not_validated(self, result):
        text = result.summary()
        assert "NASA CR-2144 Table IX-5" in text
        assert "Not validated (no published reference): dutch roll, roll subsidence, spiral" in text

    def test_relative_error_sign_convention(self):
        assert fd.Comparison("m", "zeta", 0.9, 1.0).relative_error == pytest.approx(-0.1)

    def test_all_five_modes_are_stable(self, result):
        assert set(result.modes) == {"short_period", "phugoid", "dutch_roll", "roll_subsidence", "spiral"}
        assert all(m.eigenvalue.real < 0 for m in result.modes.values())


@pytest.fixture(scope="module")
def pair():
    """Baseline, and the same case with the assumed maximum thrust doubled."""
    return fd.analyse(fd.b747_fc2()), fd.analyse(fd.b747_fc2(max_thrust_lbf=2 * 4 * 46000.0))


class TestTheAssumedThrustDoesNotReachValidatedResults:
    """Maximum thrust is the one B-747 input that is an assumption, not CR-2144 data.

    Thrust is speed-independent in this model, so the assumption should only rescale
    the trim throttle. If a future change made thrust depend on state, this test is
    where it would show up — and the validation claims would need revisiting.
    """

    def test_state_matrix_is_unchanged(self, pair):
        base, doubled = pair
        np.testing.assert_allclose(doubled.A, base.A, rtol=1e-9, atol=1e-12)

    def test_eigenvalues_are_unchanged(self, pair):
        base, doubled = pair
        for key in base.modes:
            assert doubled.modes[key].eigenvalue == pytest.approx(base.modes[key].eigenvalue, rel=1e-9)

    def test_throttle_scales_inversely(self, pair):
        base, doubled = pair
        assert doubled.trim.controls.throttle == pytest.approx(base.trim.controls.throttle / 2, rel=1e-9)


class TestBehaviourWithoutAReference:
    def test_case_without_reference_still_analyses_and_says_so(self):
        c = fd.b747_fc2()
        bare = fd.Case(c.name, c.model, c.body, c.airspeed_m_s, c.altitude_m)
        result = fd.analyse(bare)
        assert result.compare() == []
        assert "No published reference supplied" in result.summary()

    def test_failed_trim_raises_instead_of_linearising(self, monkeypatch):
        """Linearising about a non-equilibrium gives a plausible, meaningless matrix."""
        failed = TrimResult(
            state=np.zeros(13),
            controls=None,
            alpha_rad=0.0,
            theta_rad=0.0,
            residuals=np.array([1.0, 0.0, 0.0]),
            converged=False,
            message="forced failure",
        )
        monkeypatch.setattr("flightdyn.api.trim_straight_level", lambda *a, **k: failed)
        failed_summary = "trim FAILED"
        monkeypatch.setattr(TrimResult, "summary", lambda self: failed_summary)
        with pytest.raises(RuntimeError, match="trim did not converge"):
            fd.analyse(fd.b747_fc2())


class TestCommandLine:
    def test_prints_the_validation_table(self, capsys):
        assert main([]) == 0
        out = capsys.readouterr().out
        assert "short period" in out and "-1.9%" in out and "-0.4%" in out

    def test_version_flag(self, capsys):
        with pytest.raises(SystemExit) as exc:
            main(["--version"])
        assert exc.value.code == 0
        assert capsys.readouterr().out.startswith("flightdyn ")

    def test_version_attribute_is_a_string(self):
        assert isinstance(fd.__version__, str) and fd.__version__


class TestModifiedDerivatives:
    """with_derivatives() underpins the sensitivity example, so its physics is checked."""

    def test_no_change_reproduces_the_original_exactly(self, result):
        same = fd.b747_fc2().with_derivatives(Cm_alpha=b747.FC2_LONGITUDINAL.Cm_alpha)
        assert np.array_equal(fd.analyse(same).A, result.A)

    def test_modified_aircraft_is_not_validated_against_the_original_data(self):
        modified = fd.b747_fc2().with_derivatives(Cm_q=-30.0)
        assert modified.reference_modes == {}
        assert "modified: Cm_q=-30" in modified.name
        assert fd.analyse(modified).compare() == []

    def test_unknown_name_is_rejected(self):
        with pytest.raises(TypeError, match="Cm_alfa"):
            fd.b747_fc2().with_derivatives(Cm_alfa=-1.0)

    def test_lateral_derivatives_route_to_the_lateral_set(self):
        base = fd.b747_fc2()
        changed = base.with_derivatives(Cn_beta=2 * b747.FC2_LATERAL.Cn_beta)
        assert changed.model.lat.Cn_beta == 2 * b747.FC2_LATERAL.Cn_beta
        assert changed.model.lon == base.model.lon

    # The trends below are textbook flight mechanics. The model is not told them;
    # they must emerge from the equations of motion.

    def test_more_static_stability_raises_short_period_frequency(self):
        base = fd.b747_fc2().model.lon.Cm_alpha
        w = [
            fd.analyse(fd.b747_fc2().with_derivatives(Cm_alpha=k * base)).modes["short_period"].omega_n
            for k in (0.7, 1.0, 1.3)
        ]
        assert w[0] < w[1] < w[2]

    def test_more_pitch_damping_raises_short_period_damping(self):
        base = fd.b747_fc2().model.lon.Cm_q
        z = [
            fd.analyse(fd.b747_fc2().with_derivatives(Cm_q=k * base)).modes["short_period"].zeta
            for k in (0.7, 1.0, 1.3)
        ]
        assert z[0] < z[1] < z[2]

    def test_more_weathercock_stability_raises_dutch_roll_frequency(self):
        base = fd.b747_fc2().model.lat.Cn_beta
        w = [
            fd.analyse(fd.b747_fc2().with_derivatives(Cn_beta=k * base)).modes["dutch_roll"].omega_n
            for k in (0.7, 1.0, 1.3)
        ]
        assert w[0] < w[1] < w[2]
