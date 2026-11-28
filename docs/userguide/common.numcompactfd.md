# Compact finite differences

`aerokit.common.numcompactfd.CompactFiniteDifference` builds first and second
derivative operators on a uniform grid. It supports fourth- and sixth-order
compact interior schemes, periodic grids and explicit one-sided boundary
closures. On periodic grids `xmax` is excluded; otherwise both endpoints are
included.

```python
import numpy as np
from scipy.sparse.linalg import spsolve
from aerokit.common.numcompactfd import CompactFiniteDifference

grid = CompactFiniteDifference(64, 0, 2*np.pi, periodic=True, order=4)
u = np.sin(grid.x)
A, B = grid.matrices(1)       # sparse CSC: A u' = B u
du = spsolve(A, B @ u)
D = grid.matder(1)            # dense: D = solve(A, B)
assert np.allclose(D @ u, du)
```

`matrices(2)` and `matder(2)` provide second derivatives. The derivative
matrices alone do not impose boundary conditions on a differential equation:
assemble those in the problem's equations. For example, if boundary conditions
have been incorporated consistently into `A`, `B` and `f`, the system
`D u = f` is equivalent to `B u = A f`. Applying a boundary condition only
after forming `D` is generally not equivalent to replacing rows in `A` and
`B` before forming it. Periodic derivative systems also have a constant null
space; solving for `u` requires a compatibility condition and a gauge.

The dense matrix requires quadratic storage. Keeping the sparse matrices avoids
forming it; periodic matrices have wrap-around entries. See the
[notebook](../examples/common.numcompactfd.ipynb) for a numerical example.

## Smoothly clustered grids

`ClusteredMapping` provides a monotone map from a uniform computational
coordinate ξ in [0, 1] to a physical interval. The following concentrates
points near the jet shear-layer midpoint while retaining the domain endpoints:

```python
from aerokit.common.numcompactfd import ClusteredMapping, CompactFiniteDifference

mapping = ClusteredMapping(0.02, 10., center=1., width=0.5, strength=2.)
grid = CompactFiniteDifference(101, 0.02, 10., mapping=mapping)
A, B = grid.matrices(1)  # A u_r = B u; both remain sparse
```

Here `grid.h` is the computational spacing, and the physical intervals are
`np.diff(grid.x)`. Mapped grids are currently nonperiodic and require positive
Jacobian. For a mapped second derivative, `C, B, E =
grid.second_derivative_constraints()` gives `C u_rr = B u - E u_r`.
`matder(2)` eliminates `u_r` and returns a dense matrix; `matrices(2)` is
unavailable for mapped grids because the coupled sparse formulation needs
the first-derivative constraint too. This map does not suppress checkerboard
components and does not change the boundary conditions.
