# Method of characteristics used in these examples

## Scope

The solver computes steady, continuous, supersonic flow in a two-dimensional
planar or axisymmetric domain. It is intended for smooth regions without
shocks. A detected crossing of characteristics indicates that the continuous
solution is becoming multivalued and that shock fitting or another model is
needed.

The implementation separates the physical compatibility kernel from two
geometric marching kernels. `VerticalFront` places points on prescribed axial
stations and interpolates characteristic data from the preceding front.
`CharacNet` instead places downstream points at direct C+ and C− intersections
and determines their streamwise positions as part of the solution.

## Planar compatibility relations

For a perfect gas in planar, isentropic flow, define the flow angle `theta`,
the Mach angle `mu`, and the Prandtl--Meyer angle `omega`:

```text
mu    = asin(1 / M)
K+    = theta - omega(M)    constant along C+
K-    = theta + omega(M)    constant along C-
dy/dx = tan(theta + mu)     on C+
dy/dx = tan(theta - mu)     on C-
```

Given the two invariants at an interior point,

```text
theta = (K+ + K-) / 2
omega = (K- - K+) / 2
M     = inverse_Prandtl_Meyer(omega)
```

The class `IsentropicInvariantKernel` contains these physical relations. The
front marcher only handles geometry, interpolation, iteration, and boundary
conditions. Another kernel can therefore replace the compatibility laws,
characteristic angles, source terms, or thermodynamic reconstruction.

In axisymmetric flow, `K+` and `K-` are not constant: the kernel adds the
radius source term integrated over each marching segment. The symmetry axis
is treated as a zero-angle bottom wall.

## `VerticalFront` discrete mesh

Let:

- `Nx = len(x) = nstation` be the number of axial fronts;
- `Ny = len(inlet_y) = npoint` be the number of points on every front;
- `x[i]` be strictly increasing;
- `eta[j]` be the normalized position of inlet point `j` between the inlet
  bottom and top boundaries.

The transverse point locations at every new station are

```text
y[i,j] = y_bottom(x[i])
       + eta[j] * (y_top(x[i]) - y_bottom(x[i])).
```

Thus, every front has the same `Ny`, but its physical spacing follows the
local channel height. The lines joining equal values of `j` are only
structured mesh lines; they are generally **not streamlines and not
characteristics**. Actual C+ and C− segments are defined by their stored foot
coordinates on the preceding front.

The solution arrays have shape `(Nx, Ny)`. The method stores `x`, `y`, Mach
number, flow angle, density, pressure, and both characteristic-foot maps, so
memory use is proportional to `Nx * Ny`.

## `VerticalFront` march from one front to the next

Suppose front `i-1` is known. For a trial state `(theta, M)` at point
`(x[i], y[i,j])`, the local C+ or C− direction is used to trace a straight
segment backward:

```text
y_foot = y[i,j] - (x[i] - x[i-1]) * tan(alpha),
```

where `alpha = theta + mu` for C+ and `alpha = theta - mu` for C−. The
appropriate invariant is linearly interpolated at `y_foot` on front `i-1`.
For axisymmetric flow, the compatibility-source increment is then added.

Because the characteristic direction depends on the unknown new state, every
interior point uses a fixed-point iteration:

1. initialize `theta` and `M` from the same transverse index on front `i-1`;
2. trace C+ and C− back to front `i-1`;
3. interpolate `K+` and `K-` at their respective feet;
4. reconstruct a new `theta` and `M` from the two invariants;
5. repeat until both changes are smaller than `tolerance`.

The defaults are `tolerance=1e-10` and `max_iterations=40`. Failure to
converge raises an error rather than silently accepting an inconsistent foot.

The characteristic foot must remain inside the preceding front. If it does
not, the axial step is too large for the prescribed fronts or the boundary
configuration, and the solver asks for a smaller `x` spacing.

## `CharacNet` natural mesh

`CharacNet` does not receive prescribed axial stations. Starting from an inlet
front with `N` points, it first computes the `N-1` direct intersections of C+
and C− characteristics from adjacent points. The following front again has
`N` points: its interior points intersect adjacent characteristics from the
staggered front, while its endpoints intersect the incoming characteristic
with each wall and apply tangency. Mean endpoint and destination directions
are iterated together with the new state.

The solve argument is the maximum `nfront`. By default, both `result.x` and
`result.y` have shape `(nfront, npoint)`. With `CharacNet(x_stop=...)`, marching
instead returns after the first boundary-inclusive front lying wholly beyond
that coordinate. Interior-only fronts store `NaN` in their unused final entry.
The streamwise half-step is initially set by the transverse point spacing and
the Mach angle. Since a natural front can become strongly distorted,
continuation stops if an intersection no longer advances downstream or if the
transverse ordering folds. Continuing past that point requires a new front
topology or remeshing.

Equal point indices are not streamlines in either marcher. Transporting a
nonuniform stagnation or entropy profile through `CharacNet` therefore needs a
separate streamline interpolation model; the standard isentropic examples use
uniform inlet total conditions.

## Boundary points

At a solid bottom wall, tangency supplies `theta`; the arriving C− invariant
supplies the second relation. At a solid top wall, tangency is combined with
the arriving C+ invariant.

A `NonReflectingBoundary` can replace the top wall. It prescribes the outgoing
`K- = theta + omega` value and combines it with the C+ information arriving
from the interior. This is particularly useful for truncating a planar simple
wave without introducing an artificial reflection from a distant solid wall.

## Choosing `nstation` and `npoint`

There is no universal optimal pair because the required resolution depends
on Mach angle, wall curvature, channel height, and proximity to a
characteristic intersection. The following procedure is recommended.

### Axial resolution: `nstation`

`nstation` determines `Delta x`. It must be fine enough that:

- every C+ and C− foot remains on the immediately preceding front;
- curved walls are resolved by several stations over each geometric
  transition length;
- characteristic directions change little across one strip;
- the result changes negligibly when `nstation` is approximately doubled.

For a uniform grid, `Delta x = (x_max - x_min)/(nstation - 1)`. A useful
initial estimate compares the characteristic transverse displacement
`Delta x * abs(tan(theta +/- mu))` with the local transverse spacing
`Delta y`. This displacement need not be smaller than `Delta y`, because the
solver interpolates between front points, but very large ratios reduce
accuracy and make boundary-foot failures more likely.

Wall transitions deserve special attention. A smoothing length should
normally contain at least 10--20 axial intervals for a first calculation,
followed by a convergence study. More stations are required near rapid
compression, rapid expansion, or the first expected characteristic crossing.
The `x` array may be nonuniform, so points can be clustered in these regions.

### Transverse resolution: `npoint`

`npoint` controls interpolation of the two invariants across each front. Use
enough points to resolve inlet gradients and waves crossing the channel. At
least three points are required, but this is only an API minimum, not a useful
engineering resolution.

Typical starting values are 41--81 points for a smooth simple wave and
81--161 points for comparisons requiring accurate transverse profiles. A
high distant top wall increases the channel height and therefore requires
more transverse points to maintain the same local `Delta y`. A compact
nonreflecting boundary can reduce this cost substantially.

Refine `nstation` and `npoint` independently. Refining both simultaneously
can hide which discretization controls the error. Compare Mach number and
angle on a fixed physical line using `interpolate_line` or on fixed query
points using `interpolate_mesh`.

### Resolutions used by the examples

| Case | Axial fronts | Points/front | Purpose |
| --- | ---: | ---: | --- |
| Uniform channel | 101 | 81 | Exact preservation test |
| Smooth expansion | 41/81/161 | 61/121/241 | Three-grid convergence study |
| Slowly varying nozzle | 401 | 81 | Comparison with quasi-1D theory |
| Bump, high top wall | 221 | 161 | Distant-wall reference |
| Bump, nonreflecting top | 441 | 81 | Compact simple-wave domain |

These values are validation choices, not hard-coded solver requirements.

## Characteristic crossings

After completing a strip, the solver can compare segments within each family.
The `intersection_policy` options are:

- `"record"`: store crossings in `result.crossings`;
- `"raise"`: stop when a crossing is detected;
- `"ignore"`: skip the diagnostic.

The direct crossing search compares pairs of same-family segments and can be
expensive for very large `Ny`. Use `"ignore"` only when another validity check
is available or crossings are known to be irrelevant for the calculation.

The plotting utilities reconstruct C+ and C− paths from the foot maps. They
must not be confused with equal-index mesh lines.

## Thermodynamic assumptions

By default, `solve(..., check=True)` requires uniform inlet stagnation
pressure and stagnation temperature. Static pressure and density are then
reconstructed from Mach number with isentropic perfect-gas relations.

With `check=False`, nonuniform inlet total quantities are retained along the
transverse mesh labels. This is a frozen-profile approximation, not a complete
rotational MOC model. A rigorous non-isentropic method requires a suitable
replacement kernel and usually a streamline or entropy equation.

## Convergence and validation workflow

For a new geometry:

1. begin with a smooth wall and a moderate grid;
2. display the actual C+/C− mesh, optionally using `animate=True`;
3. verify that no foot leaves the previous front and inspect crossings;
4. double `nstation` while holding `npoint` fixed;
5. double `npoint` while holding the accepted `nstation` fixed;
6. compare results on fixed physical cuts, not only at mesh indices;
7. check mass flow and an analytic, simple-wave, or quasi-1D solution when
   available.

Animation is a diagnostic only. Its default `point_skip=4` thins displayed
markers so the characteristic segments remain visible; it does not skip any
computed points or alter the solution.

## Minimal setup

```python
import numpy as np

from aerokit.moc import MOC2D, VerticalFront, Wall
from aerokit.aero.model2D import State2DMach

x = np.linspace(0.0, 1.0, 101)       # Nx axial fronts
inlet_y = np.linspace(0.0, 1.0, 81)  # Ny points per front

solver = MOC2D(
    bottom=Wall.line(0.0),
    top=Wall.line(1.0),
    marcher=VerticalFront(),
    intersection_policy="record",
)
result = solver.solve(
    x,
    inlet_y,
    State2DMach(Mach=2.0, angle=0.0),
    animate=False,
)
```

The reusable implementation is in `aerokit/moc`; characteristic plotting and
live animation are in `aerokit/moc/plot.py`.
