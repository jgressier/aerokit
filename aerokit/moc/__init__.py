"""Steady supersonic method-of-characteristics tools.

The public API gathers boundary definitions, physical kernels, planar and
axisymmetric solvers, interpolation, crossing diagnostics, and analytic
simple-wave support.  Plotting remains available from :mod:`aerokit.moc.plot`
so importing the numerical package does not import Matplotlib.
"""

from .boundary import NonReflectingBoundary, Wall
from .diagnostics import (
    CharacteristicCrossing,
    CharacteristicIntersectionError,
    characteristic_crossings,
)
from .kernel import IsentropicInvariantKernel, MOCInvariantKernel
from .marching import CharacNet, VerticalFront
from .result import MOCResult, interpolate_line, interpolate_mesh
from .simplewave import PlanarSimpleWave, SimpleWaveIntersectionError, WallLike
from .solver import MOC2D, MOC2DAxi

__all__ = [
    "CharacteristicCrossing",
    "CharacteristicIntersectionError",
    "CharacNet",
    "IsentropicInvariantKernel",
    "MOC2D",
    "MOC2DAxi",
    "MOCInvariantKernel",
    "MOCResult",
    "NonReflectingBoundary",
    "PlanarSimpleWave",
    "SimpleWaveIntersectionError",
    "Wall",
    "WallLike",
    "VerticalFront",
    "characteristic_crossings",
    "interpolate_line",
    "interpolate_mesh",
]
