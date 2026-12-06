# Method of characteristics

The `aerokit.moc` package computes steady, continuous supersonic flows by
marching characteristic information downstream. The current solver supports
planar and axisymmetric perfect-gas regions without shocks. A calculation is
assembled from boundaries, an inlet state, a physical compatibility kernel,
and a set of axial stations.

## Main classes

### Boundaries

`Wall` describes a solid boundary through its ordinate and tangent angle. Use
`Wall.line` for a straight wall and `Wall.axis` for an axis of symmetry.

```python
from aerokit.moc import Wall

bottom = Wall.line(y0=0.0)
top = Wall.line(y0=1.0)
```

`NonReflectingBoundary` truncates a simple-wave domain without reflecting the
outgoing wave. Instead of imposing tangency, it prescribes the outgoing
$C^-$ compatibility invariant $\theta+\omega$.

### Solvers and results

`MOC2D` defines a planar domain, its physical compatibility kernel, and its
geometric marching strategy. `MOC2DAxi` uses the corresponding axisymmetric
compatibility source terms and supplies a symmetry axis by default. Both return
an `MOCResult` containing the coordinates, Mach number, flow angle, density,
pressure, characteristic feet, and detected same-family crossings.

```python
import numpy as np

from aerokit.aero.model2D import State2DMach
from aerokit.moc import MOC2D, Wall

x = np.linspace(0.0, 1.0, 101)
inlet_y = np.linspace(0.0, 1.0, 81)
result = MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(
    x, inlet_y, State2DMach(Mach=2.0)
)
```

### Marching strategies

`VerticalFront` is the default. It imposes the points on prescribed vertical
stations and interpolates the two characteristic feet on the previous front.
Passing it explicitly can make a comparison unambiguous:

```python
from aerokit.moc import MOC2D, VerticalFront

solver = MOC2D(bottom, top, marcher=VerticalFront())
result = solver.solve(x, inlet_y, inlet_state)
```

`CharacNet` instead places every downstream point at the direct intersection
of an incoming $C^+$ and $C^-$ characteristic. Its first solve argument is the
number of fronts rather than an array of prescribed locations:

```python
from aerokit.moc import CharacNet, MOC2D

solver = MOC2D(bottom, top, marcher=CharacNet(x0=0.0, x_stop=length))
result = solver.solve(500, inlet_y, inlet_state)
```

With `x_stop`, the solve argument is a maximum front count: marching stops on
the first boundary-inclusive front lying entirely downstream of the requested
coordinate. This prevents an otherwise valid calculation from continuing into
a later folded region merely to exhaust an arbitrary front count.

The net uses staggered fronts: boundary-inclusive fronts contain $N$ points,
while the intervening fronts contain the $N-1$ intersections of adjacent
characteristics. The unused final array entry is `NaN`. The natural net
generally has a different streamwise coordinate at every point, so `result.x`
is two-dimensional. `result.x_grid` provides a common coordinate interface for
both marchers. A `CharacNet` front can eventually fold or fail to advance in a
strongly distorted flow; this is a topological limitation of continuing the
same front, not a request for a smaller prescribed axial step.

`interpolate_mesh` evaluates result fields at arbitrary physical coordinates,
while `interpolate_line` samples a prescribed segment. Points outside the
computed domain receive `NaN` by default.

`result.iterations` records the number of outer fixed-point iterations at each
node. An inlet or unused node is `-1`, while `0` denotes a non-iterative wall
evaluation. `result.iteration_statistics()` reports the minimum, mean and
maximum over iterative nodes only, together with the counts of iterative and
direct nodes. These counts do not include iterations internal to the
Prandtl--Meyer inversion; the two marchers also use different local equations.

For `CharacNet`, exhausting `max_iterations` normally raises `RuntimeError`.
For a diagnostic approximate march, select
`CharacNet(iteration_policy="accept")`: the last iterate is used and each
unconverged node is listed in `result.unconverged`, with its coordinates,
final update and iteration count. This does not bypass geometric checks or
ensure that the approximate solution is accurate. The diagnostic example
`examples/moc/characnet__debug.py` also plots the computed parent-to-child
segments if a calculation stops before a result can be returned.

### Compatibility kernels

`MOCInvariantKernel` defines the interface between the geometric marcher and
the governing compatibility equations. `IsentropicInvariantKernel` is the
provided perfect-gas implementation. In planar flow it transports

$$
K^+ = \theta-\omega, \qquad K^- = \theta+\omega,
$$

where $\omega$ is the Prandtl--Meyer angle. In axisymmetric flow, source terms
are integrated along the characteristic segments.

This separation allows future kernels to introduce differential or integral
compatibility relations independently of the selected `VerticalFront` or
`CharacNet` geometric marcher.

### Analytic simple waves

`PlanarSimpleWave` constructs the analytic simple wave generated by a smooth
wall. It provides wall states, straight $C^+$ rays, vertical profiles, and an
estimate of the first adjacent-ray intersection. Beyond that intersection the
continuous simple-wave solution is multivalued and a shock treatment is
required.

### Plotting and path tracing

The optional `aerokit.moc.plot` module contains:

- `plot_characteristic_mesh` for reconstructed $C^+$ and $C^-$ paths;
- `plot_simple_wave` for analytic straight-ray bundles;
- `CharacteristicFlow` and `SimpleWaveFlow` for local direction fields;
- `integrate_path` and `plot_path` for streamlines and characteristics;
- `MOCProgressAnimator` for displaying the downstream march.

Importing `aerokit.moc` itself does not import Matplotlib.

## Numerical guidance

With `VerticalFront`, axial spacing must be small enough that every
backward-traced characteristic foot remains on the previous front. With
`CharacNet`, transverse inlet spacing determines the initial streamwise step;
increase the requested front count to extend the solution downstream. Use
`intersection_policy="raise"` while developing a case when a smooth solution
must be guaranteed. Use `"record"` to retain crossing diagnostics or
`"ignore"` when they are unnecessary and performance is more important.

The current thermodynamic reconstruction assumes uniform inlet stagnation
conditions. Shocks, entropy layers, fitted free boundaries, and rotational
streamline transport require additional models and are not yet handled by the
standard kernel.

## Examples

- [Smooth-wall simple wave](../examples/moc.simple-wave.ipynb)
- [Centered Prandtl--Meyer expansion](../examples/moc.prandtl-meyer.ipynb)
- [Slowly varying nozzle](../examples/moc.nozzle.ipynb)
- [Bump marcher comparison and crossing limit](../examples/moc.bump.ipynb)
