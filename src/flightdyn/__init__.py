"""Six-degree-of-freedom aircraft flight dynamics.

Trim, numerical linearisation and modal analysis, verified and validated against
NASA CR-2144 (Boeing 747, flight condition 2). Quick start::

    import flightdyn as fd

    result = fd.analyse(fd.b747_fc2())
    print(result.summary())

The lower-level modules remain public and are the source of truth:
``frames``, ``dynamics``, ``atmosphere``, ``aerodynamics``, ``trim``,
``analysis.linear`` and ``aircraft.b747``.
"""

from importlib.metadata import PackageNotFoundError, version

from .api import Analysis, Case, Comparison, analyse, b747_fc2

try:
    __version__ = version("flightdyn")
except PackageNotFoundError:  # running from a source tree without installing
    __version__ = "0.0.0+unknown"

__all__ = ["Analysis", "Case", "Comparison", "__version__", "analyse", "b747_fc2"]
