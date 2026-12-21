"""Command-line entry point: ``flightdyn`` or ``python -m flightdyn``.

Reproduces the repository's headline validation in one command — useful as an
installation check and as the shortest possible demonstration.
"""

from __future__ import annotations

import argparse
import sys

from . import __version__, analyse, b747_fc2


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="flightdyn",
        description=(
            "Trim and linearise the Boeing 747 at NASA CR-2144 flight condition 2, "
            "and compare the modes with the published values."
        ),
    )
    parser.add_argument("--version", action="version", version=f"flightdyn {__version__}")
    parser.parse_args(argv)

    result = analyse(b747_fc2())
    print(result.summary())
    return 0


if __name__ == "__main__":
    sys.exit(main())
