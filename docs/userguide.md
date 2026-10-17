# User Guide

The `aerokit` package mainly consists in `aerokit.aero` module for various gas function computations. Default gas definition is handled in `aerokit.common.defaultgas` module.

Most implemented functions use normalized properties.

## `aerokit.common` module

- [`numspectral`](userguide/common.numspectral.md): Chebyshev collocation,
  coordinate mappings, and two-domain interface constraints for spectral
  stability and boundary-value problems.

## `aerokit.aero` module

- `Isentropic`: isentropic functions for compressible ideal flows (total quantities)
- `MassFlow`: mass flow normalization, choking, 1D nozzle
- `Supersonic`: supersonic specific functions (invariants, Prandtl-Meyer/Busemann function)
- `ShockWave`: 2D or conical shockwaves (Rankine-Hugoniot equations)
- `Propulsion`: flow functions for thrust
- `Fanno`: Fanno 1D flow (momentum source)
- `Rayleigh`: Rayleigh 1D flow (energy source)
- `model1D`: class for 1D compressible state
- `model2D`: 2D compressible states represented with either velocity components or Mach number and angle (suitable for supersonic flows)
- `unsteady1D`: extended class for 1D unsteady computations

## `aerokit.moc` package

`aerokit.moc` provides steady two-dimensional method-of-characteristics tools
for supersonic flow. It includes planar and axisymmetric front-marching
solvers, solid and non-reflecting boundaries, characteristic-intersection
diagnostics, analytic planar simple waves, interpolation, and plotting tools.

See the [MOC guide](userguide/moc.md) for the main classes and the assumptions
of the current implementation. The examples cover an [analytic simple
wave](examples/moc.simple-wave.ipynb), a [centered Prandtl--Meyer
expansion](examples/moc.prandtl-meyer.ipynb), and a [slowly varying
nozzle](examples/moc.nozzle.ipynb).

## `aerokit.instance` module

- `riemann`: solution for generalized Riemann problems (shock tube)
- `nozzle`: solution of 1D nozzle problem
- `SWinteraction`: computation of interaction of two shock waves (at least one weak shock)

## `aerokit.stability` module

- `OrrSommerfeldt`: Orr-Sommerfeldt equations for the temporal stability of 1D parallel incompressible flow
- `Euler`: Linearized 1D compressible Euler (inviscid) equations
