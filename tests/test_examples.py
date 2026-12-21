"""Every script in examples/ must run end to end and print what it promises.

Examples that silently stop working are worse than none: they are the first
thing a new user tries. Each runs in a subprocess, exactly as a user would.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("matplotlib", reason="examples need the [plot] extra")

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"

EXPECTED = {
    "01_validate_the_747.py": ["NASA CR-2144 Table IX-5", "-1.9%", "01_pole_map.png"],
    "02_mode_time_histories.py": ["short period: T = 8.7 s", "phugoid:      T = 49.7 s"],
    "03_stability_derivative_sensitivity.py": ["Cm_alpha", "Cm_q", "03_sensitivity.png"],
}


def test_every_example_is_covered():
    assert {p.name for p in EXAMPLES.glob("[0-9]*.py")} == set(EXPECTED)


@pytest.mark.examples
@pytest.mark.parametrize("script", sorted(EXPECTED))
def test_example_runs(script):
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONIOENCODING": "utf-8"}
    proc = subprocess.run(
        [sys.executable, str(EXAMPLES / script)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
        timeout=300,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    for fragment in EXPECTED[script]:
        assert fragment in proc.stdout, f"{script} did not print {fragment!r}"
