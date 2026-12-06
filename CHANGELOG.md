# Changelog & Release Notes

## Upgrading

To upgrade to the latest version of `aerokit` use `pip`:

```bash
pip install aerokit --upgrade
```

You can determine your currently installed version using this command:

```bash
pip show aerokit
```

## Versions

### Unreleased

#### new

- `moc`: dedicated method-of-characteristics package with planar and axisymmetric solvers, configurable physical kernels, wall and non-reflecting boundaries, crossing diagnostics, mesh interpolation, and analytic simple waves.
- `moc`: `VerticalFront` and `CharacNet` geometric marching kernels for prescribed axial fronts and direct characteristic-intersection nets.
- `moc.CharacNet`: optional target coordinate for stopping on the first complete front downstream of a requested domain.
- `moc`: per-node iteration counts and statistics; `CharacNet` can optionally accept and report nodes that reach the iteration limit.
- `moc`: evaluate axisymmetric compatibility sources using midpoint flow states along characteristic segments.
- `moc.plot`: reusable streamline/characteristic direction fields and path tracing, MOC progress animation, reconstructed meshes, and default-styled simple-wave ray bundles.

### [1.5.0](https://pypi.org/project/aerokit/) (2026-10-18)

#### new

- `aero.ShockWave.downstream_Mach`: downstream Mach number for an oblique shock from its upstream Mach number and shock angle.
- `instance.SWinteraction.ShockInteraction.solve_triple_point`: bracketed three-shock intersection solver returning balanced reflected and Mach-stem states.
- `aero.plot.shockpolar.plot_state`: plot and annotate flow states on pressure polars.

#### changed

- `aero.plot.shockpolar.plot_theta_pressure`: optional `sigma_range` restricts a plotted polar to a shock-angle interval.
- `aero.plot.geom.Wall`: configurable filled-wall style for physical-domain plots.
- Shock-polar examples are grouped under `examples/aero/polars` and extended with reflection and interaction cases.

#### fixed

- `instance.SWinteraction`: use the strong-shock angle when an interaction creates a Mach stem.

### [1.4.0](https://pypi.org/project/aerokit/) (2026-10-17)

#### new

- `common.numspectral.MultiDomainChebCollocation`: two Chebyshev subdomains joined at an internal interface 
- `common.mapping`: coordinate-mapping framework for spectral collocation, including additional centre-clustered mappings

#### fixed

- fix bug in `stability.NSaxi` (compressible parallel Euler/NS model)
- preserve default gamma in `aero.Rayleigh`, `aero.model1D`, `aero.model2D`
- bug fix in pressure computation in `aero.model1D.state_isentropic_Mach`

### [1.3.0](https://pypi.org/project/aerokit/) (2026-08-06)

#### new

- `aero.ShockWave`: maximum deviation, and Mach at maximum deviation and sonic points
- `aero.model2D`: 2d supersonic state models with velocity-component and Mach/angle representations
- `instance.SWinteraction`: new instance modeling two shocks interaction and solve downstream slip line equilibrium
- `aero.plot.Geom` class (for flow-solutions jupyterbook)
- `common.mapping`: coordinate-mapping framework for spectral collocation, including affine and semi-infinite rational/algebraic mappings
- `stability.NS.NSaxi`: inviscid compressible axisymmetric Navier--Stokes temporal stability operator (with example)

#### changed

- `common.numspectral.ChebCollocation`: differentiation matrices are computed on the reference Chebyshev interval; physical derivatives are obtained through the selected mapping.
- `stability.OrrSommerfeld`: supports a supplied differentiation operator; multi-domain interface conditions enforce continuity of the first three derivatives.
- `stability.OrrSommerfeld` and eigenvalue-selection utilities: small API and documentation improvements.

#### breaking changes

- `aero.CompressibleFlow` now raises an import error. Import the required functions from `aero.Isentropic`, `aero.Supersonic`, or `aero.MassFlow` instead.

#### fix

- `aero.ShockWave`: handle negative deviation and right branches of polar
- `stability.NS.NSaxi`: cylindrical terms and axis regularity boundary conditions now depend on the azimuthal mode number.
- `stability` generalized eigensolvers can filter numerically spurious infinite eigenvalues from singular mass matrices.
- Documentation and CI configuration updated for current Python and documentation.

### [1.2.1](https://pypi.org/project/aerokit/) (2023-12-10)

#### new

- `common.numspectral` extrapolation and fitting
- `stability.Euler` with Rankine-Hugoniot conditions

#### fixed

- compilation of documentation on readthedocs
 
### [1.2.0](https://pypi.org/project/aerokit/) (2023-11-22)

#### new

- `common.numspectral` subpackage with Chebyshev derivation operator
- `stability.OrrSommerfeld` with new Orr-Sommerfeld model
- `stability.Euler` with new Linearized Euler model
- eigenvalue problem, solver, sorting functions, convergence with Rayleigh method

### [1.1.3](https://pypi.org/project/aerokit/) (2021-06-02)

#### fixed

- `instance.riemann`: fix wave speeds for right wave if it is an expansion

### [1.1.2](https://pypi.org/project/aerokit/) (2021-04-15)

#### fixed

- remove debug print in `aero.ShockWave` conical functions
- add reverse function `conical_Mach_walldeflection_sigma` (upstream Mach number from conical wall deflection and shock angle)

### [1.1.1](https://pypi.org/project/aerokit/) (2021-03-29)

#### changed

- save and restore default in `common.defaultgas`
- change Pi to Pt in `ShockWave` functions (backward compatibility handled)

#### fixed

- improve `aero.MassFlow` initialization for Sigma to Mach computations
- `instance.nozzle` is now using prescribed gamma
- some recommended fixes by LGTM code analysis
- improve test coverage

### [1.1.0](https://pypi.org/project/aerokit/) (2021-02-05)

#### changed

- changed total/stagnation notation Ti,Pi to Tt,Pt (backward compatibility handled)
- moved `nozzle` and `riemann` to `instance.*` submodule 

### [1.0.0](https://pypi.org/project/aerokit/) (2021-01-20)

- `aero.Isentropic` submodule: classical compressible isentropic flow functions
- `aero.ShockWave` submodule: local (2D) and conical shock functions (shock angle and deviation)
- `aero.Supersonic` submodule: supersonic 2D invariants, Busemann/Prandtl meyer functions
- `aero.Massflow` submodule: 1D massflow functions
- `aero.Fanno` submodule: theoretical solution of Fanno 1D flow (momentum source)
- `aero.Rayleigh` submodule: theoretical solution of Rayleigh 1D flow (energy source)
