"""Steady two-dimensional and axisymmetric method of characteristics.

The solver marches a structured front downstream from prescribed supersonic
inlet data.  Planar flow uses the exact isentropic compatibility invariants
``theta - omega`` on C+ and ``theta + omega`` on C-.  Axisymmetric flow adds the
standard radius source term with a predictor/corrector integration.

Angles are expressed in degrees, consistently with :mod:`aerokit.aero.degree`.
The method is intended for continuous, shock-free regions.  Same-family
characteristic crossings are reported because they indicate loss of the
single-valued isentropic solution and are natural candidates for later shock
fitting.
"""

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import LinearNDInterpolator

from aerokit.aero import Isentropic as Is
from aerokit.aero import Supersonic as sup
from aerokit.aero import degree as deg
from aerokit.aero.model2D import State2DMach
from aerokit.common import defaultgas as defg


@dataclass(frozen=True)
class Wall:
    """A wall described by its ordinate and local tangent angle."""

    y: object
    angle: object = None
    name: str = "wall"

    def ordinate(self, x):
        return np.asarray(self.y(x), dtype=float)

    def tangent_angle(self, x):
        if self.angle is not None:
            return np.asarray(self.angle(x), dtype=float)
        x = np.asarray(x, dtype=float)
        step = 1.0e-6 * np.maximum(1.0, np.abs(x))
        slope = (self.ordinate(x + step) - self.ordinate(x - step)) / (2.0 * step)
        return deg.atan(slope)

    @classmethod
    def line(cls, y0, angle=0.0, x0=0.0, name="wall"):
        """Build a straight wall through ``(x0, y0)``."""
        return cls(
            y=lambda x: y0 + (np.asarray(x) - x0) * deg.tan(angle),
            angle=lambda x: np.zeros_like(np.asarray(x), dtype=float) + angle,
            name=name,
        )

    @classmethod
    def axis(cls):
        """Build the symmetry axis ``y=0``."""
        return cls.line(0.0, 0.0, name="axis")


@dataclass(frozen=True)
class NonReflectingBoundary:
    """A permeable boundary prescribing the outgoing C- invariant.

    The boundary has a geometric ordinate used to truncate the computational
    mesh, but it does not impose flow tangency.  Instead ``theta + omega`` is
    prescribed, allowing the incoming C+ information to leave without a wall
    reflection.  ``invariant`` may be a scalar or a callable of ``x``.
    """

    y: object
    invariant: object
    name: str = "nonreflecting boundary"

    def ordinate(self, x):
        return np.asarray(self.y(x), dtype=float)

    def cminus_invariant(self, x):
        if callable(self.invariant):
            return np.asarray(self.invariant(x), dtype=float)
        return np.zeros_like(np.asarray(x), dtype=float) + self.invariant

    @classmethod
    def line(cls, y, invariant, name="nonreflecting boundary"):
        return cls(
            y=lambda x: np.zeros_like(np.asarray(x), dtype=float) + y,
            invariant=invariant,
            name=name,
        )


@dataclass(frozen=True)
class CharacteristicCrossing:
    """Intersection between two characteristics of the same family."""

    family: str
    first: int
    second: int
    x: float
    y: float


class CharacteristicIntersectionError(RuntimeError):
    """Raised when same-family characteristics cross during a march."""

    def __init__(self, crossings):
        self.crossings = tuple(crossings)
        first = self.crossings[0]
        super().__init__(
            f"{first.family} characteristics {first.first} and {first.second} "
            f"cross near ({first.x:.6g}, {first.y:.6g})"
        )


class MOCInvariantKernel:
    """Interface between the MOC marching algorithm and flow physics.

    A replacement kernel defines the compatibility variables transported on
    C+ and C-, how they determine the local flow state, the characteristic
    directions, and the thermodynamic reconstruction.  This separation is
    intended for non-isentropic or alternative axisymmetric formulations.
    """

    def invariants(self, theta, mach):
        """Return arrays ``(K_plus, K_minus)`` for a local flow state."""
        raise NotImplementedError

    def state_from_invariants(self, k_plus, k_minus):
        """Return ``(theta, mach)`` from the two compatibility values."""
        raise NotImplementedError

    def state_from_wall(self, theta, invariant, family):
        """Return ``(theta, mach)`` given wall angle and one invariant."""
        raise NotImplementedError

    def characteristic_angle(self, theta, mach, family):
        """Return the physical angle of a C+ or C- characteristic."""
        raise NotImplementedError

    def source_increment(self, x0, x1, y0, y1, theta, mach, family):
        """Return the compatibility-source increment along one segment."""
        return 0.0

    def thermodynamic_fields(self, mach, pt0, rtt0, eta):
        """Return ``(rho, p)`` over the completed characteristic mesh."""
        raise NotImplementedError


class IsentropicInvariantKernel(MOCInvariantKernel):
    """Perfect-gas isentropic compatibility kernel for planar or axi flow."""

    def __init__(self, geometry="planar", gamma=defg._gamma, tolerance=1.0e-10):
        if geometry not in ("planar", "axisymmetric"):
            raise ValueError("geometry must be 'planar' or 'axisymmetric'")
        self.geometry = geometry
        self.gamma = gamma
        self.tolerance = tolerance

    def invariants(self, theta, mach):
        omega = sup.PrandtlMeyer_Mach(mach, self.gamma)
        return theta - omega, theta + omega

    def state_from_invariants(self, k_plus, k_minus):
        theta = 0.5 * (k_plus + k_minus)
        omega = 0.5 * (k_minus - k_plus)
        return theta, sup.Mach_PrandtlMeyer(omega, self.gamma)

    def state_from_wall(self, theta, invariant, family):
        if family == "C-":
            omega = invariant - theta
        elif family == "C+":
            omega = theta - invariant
        else:
            raise ValueError("family must be 'C+' or 'C-'")
        return theta, sup.Mach_PrandtlMeyer(omega, self.gamma)

    def characteristic_angle(self, theta, mach, family):
        mu = deg.asin(1.0 / mach)
        if family == "C+":
            return theta + mu
        if family == "C-":
            return theta - mu
        raise ValueError("family must be 'C+' or 'C-'")

    def source_increment(self, x0, x1, y0, y1, theta, mach, family):
        if self.geometry == "planar":
            return 0.0
        radius = 0.5 * (y0 + y1)
        if radius <= self.tolerance:
            return 0.0
        mu = deg.asin(1.0 / mach)
        alpha = self.characteristic_angle(theta, mach, family)
        denominator = radius * deg.cos(alpha)
        if abs(denominator) <= self.tolerance:
            return 0.0
        source = np.rad2deg(deg.sin(mu) * deg.sin(theta) / denominator)
        derivative = -source if family == "C+" else source
        return (x1 - x0) * derivative

    def thermodynamic_fields(self, mach, pt0, rtt0, eta):
        # eta labels the transverse mesh lines.  A kernel with a true
        # streamline/entropy equation can replace this frozen-profile model.
        pt = np.broadcast_to(np.asarray(pt0), mach.shape)
        rtt = np.broadcast_to(np.asarray(rtt0), mach.shape)
        p = pt / Is.PtPs_Mach(mach, self.gamma)
        rt = rtt / Is.TtTs_Mach(mach, self.gamma)
        return p / rt, p


@dataclass
class MOCResult:
    """Structured characteristic solution and crossing diagnostics.

    ``x`` is one-dimensional for a prescribed vertical-front march and has
    the same two-dimensional shape as ``y`` for a natural characteristic net.
    Use :attr:`x_grid` when code must support both layouts.
    """

    x: np.ndarray
    y: np.ndarray
    mach: np.ndarray
    angle: np.ndarray
    rho: np.ndarray
    p: np.ndarray
    cplus_foot_y: np.ndarray
    cminus_foot_y: np.ndarray
    crossings: list
    geometry: str
    gamma: float

    @property
    def x_grid(self):
        """Return the streamwise coordinate with the same shape as ``y``."""
        x = np.asarray(self.x, dtype=float)
        if x.ndim == 1:
            return np.broadcast_to(x[:, None], self.y.shape)
        if x.shape != self.y.shape:
            raise ValueError("x must be one-dimensional or have the shape of y")
        return x

    def state(self, station=-1):
        return State2DMach(
            self.mach[station], self.angle[station],
            self.rho[station], self.p[station], self.gamma
        )


def interpolate_mesh(result, x, y, fields=("mach", "angle", "rho", "p"),
                     fill_value=np.nan):
    """Interpolate solution fields at arbitrary physical ``(x, y)`` points.

    ``x`` and ``y`` may be scalars or broadcast-compatible arrays.  The return
    value is a dictionary whose arrays have the broadcast query shape.
    """
    x_query, y_query = np.broadcast_arrays(
        np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    )
    x_grid = result.x_grid
    mesh_valid = np.isfinite(x_grid) & np.isfinite(result.y)
    query = np.column_stack((x_query.ravel(), y_query.ravel()))
    structured_front = np.asarray(result.x).ndim == 1
    if structured_front:
        inside_x = (x_query >= result.x[0]) & (x_query <= result.x[-1])
        bottom = np.interp(x_query, result.x, result.y[:, 0])
        top = np.interp(x_query, result.x, result.y[:, -1])
        inside = inside_x & (y_query >= bottom) & (y_query <= top)
    interpolated = {}
    for field in fields:
        values = np.asarray(getattr(result, field), dtype=float)
        if values.shape != result.y.shape:
            raise ValueError(f"field {field!r} is not defined on the MOC mesh")
        field_valid = mesh_valid & np.isfinite(values)
        interpolator = LinearNDInterpolator(
            np.column_stack((x_grid[field_valid], result.y[field_valid])),
            values[field_valid], fill_value=fill_value,
        )
        field_values = np.asarray(interpolator(query)).reshape(x_query.shape)
        interpolated[field] = (
            np.where(inside, field_values, fill_value)
            if structured_front else field_values
        )
    return interpolated


def interpolate_line(result, start, end, npoint=201,
                     fields=("mach", "angle", "rho", "p"), fill_value=np.nan):
    """Interpolate solution fields along the segment ``start``--``end``."""
    start = np.asarray(start, dtype=float)
    end = np.asarray(end, dtype=float)
    if start.shape != (2,) or end.shape != (2,):
        raise ValueError("start and end must be (x, y) coordinate pairs")
    coordinate = np.linspace(0.0, 1.0, npoint)
    x = start[0] + coordinate * (end[0] - start[0])
    y = start[1] + coordinate * (end[1] - start[1])
    values = interpolate_mesh(result, x, y, fields, fill_value)
    return {"s": coordinate, "x": x, "y": y, **values}


def _segment_intersection(a0, a1, b0, b1, tolerance=1.e-12):
    """Return the strict interior intersection of two line segments."""
    p = np.asarray(a0, dtype=float)
    r = np.asarray(a1, dtype=float) - p
    q = np.asarray(b0, dtype=float)
    s = np.asarray(b1, dtype=float) - q
    cross_rs = r[0] * s[1] - r[1] * s[0]
    if abs(cross_rs) <= tolerance:
        return None
    qp = q - p
    t = (qp[0] * s[1] - qp[1] * s[0]) / cross_rs
    u = (qp[0] * r[1] - qp[1] * r[0]) / cross_rs
    if tolerance < t < 1.0 - tolerance and tolerance < u < 1.0 - tolerance:
        return tuple(p + t * r)
    return None


def characteristic_crossings(starts, ends, family):
    """Find strict interior crossings among segments of one family."""
    crossings = []
    for first in range(len(starts) - 1):
        for second in range(first + 1, len(starts)):
            point = _segment_intersection(
                starts[first], ends[first], starts[second], ends[second]
            )
            if point is not None:
                crossings.append(
                    CharacteristicCrossing(family, first, second, *point)
                )
    return crossings


class VerticalFront:
    """March on prescribed vertical fronts and interpolate characteristic feet.

    This is the original structured-front algorithm.  The first argument of
    :meth:`MOC2D.solve` is the one-dimensional array of requested ``x``
    stations when this marcher is selected.

    The method returns fields directly on user-selected cross-sections and is
    therefore convenient for profiles, section integrals, streamline
    interpolation, and comparison with one-dimensional models.  Its cost and
    memory are predictable from ``len(x) * len(inlet_y)``.  The trade-off is a
    transverse interpolation of each invariant at every step, plus an axial
    spacing restriction that keeps both feet on the preceding front.
    """

    def solve(self, solver, stations, inlet_y, inlet_state, check=True,
              animate=False):
        return solver._solve_vertical_front(
            stations, inlet_y, inlet_state, check=check, animate=animate
        )


class CharacNet:
    """March a natural net built from direct C+/C- intersections.

    Staggered fronts alternate between all boundary-inclusive points and the
    direct intersections of adjacent C+ and C- characteristics.  Consequently
    ``MOCResult.x`` is a two-dimensional array rather than a prescribed set of
    vertical stations.  The unused final entry of each interior-only front is
    stored as ``nan`` so all result fields remain rectangular arrays.

    The method avoids the previous-front interpolation of compatibility
    invariants: each interior value arrives from two actual parent nodes.  It
    also adapts its streamwise spacing to the local Mach angles.  In exchange,
    it does not place nodes on requested cross-sections, uses staggered arrays,
    and needs physical-space interpolation for section profiles.  Equal-index
    mesh lines are not streamlines, so rigorous transport of nonuniform entropy
    or stagnation conditions needs an additional streamline equation.  A
    strongly distorted front can also require topological remeshing before the
    requested number of fronts is reached.

    Parameters
    ----------
    x0 : float, optional
        Streamwise coordinate of the inlet front.
    """

    def __init__(self, x0=0.0):
        self.x0 = float(x0)

    @staticmethod
    def _line_intersection(plus, plus_slope, minus, minus_slope, tolerance):
        denominator = plus_slope - minus_slope
        if abs(denominator) <= tolerance:
            raise ValueError("C+ and C- characteristics are locally parallel")
        x = (
            minus[1] - plus[1]
            + plus_slope * plus[0] - minus_slope * minus[0]
        ) / denominator
        y = plus[1] + plus_slope * (x - plus[0])
        return x, y

    def _interior_point(self, solver, plus_parent, minus_parent):
        xp, yp, theta_plus, mach_plus, k_plus_parent = plus_parent
        xm, ym, theta_minus, mach_minus, k_minus_parent = minus_parent
        theta_guess = 0.5 * (theta_plus + theta_minus)
        mach_guess = 0.5 * (mach_plus + mach_minus)
        plus_parent_angle = solver.kernel.characteristic_angle(
            theta_plus, mach_plus, "C+"
        )
        minus_parent_angle = solver.kernel.characteristic_angle(
            theta_minus, mach_minus, "C-"
        )
        x_guess, y_guess = self._line_intersection(
            (xp, yp), deg.tan(plus_parent_angle),
            (xm, ym), deg.tan(minus_parent_angle), solver.tolerance,
        )

        for _ in range(solver.max_iterations):
            plus_angle = 0.5 * (
                plus_parent_angle
                + solver.kernel.characteristic_angle(
                    theta_guess, mach_guess, "C+"
                )
            )
            minus_angle = 0.5 * (
                minus_parent_angle
                + solver.kernel.characteristic_angle(
                    theta_guess, mach_guess, "C-"
                )
            )
            x_new, y_new = self._line_intersection(
                (xp, yp), deg.tan(plus_angle),
                (xm, ym), deg.tan(minus_angle), solver.tolerance,
            )
            k_plus = k_plus_parent + solver.kernel.source_increment(
                xp, x_new, yp, y_new, theta_guess, mach_guess, "C+"
            )
            k_minus = k_minus_parent + solver.kernel.source_increment(
                xm, x_new, ym, y_new, theta_guess, mach_guess, "C-"
            )
            theta_new, mach_new = solver.kernel.state_from_invariants(
                k_plus, k_minus
            )
            difference = max(
                abs(x_new - x_guess), abs(y_new - y_guess),
                abs(theta_new - theta_guess), abs(mach_new - mach_guess),
            )
            if difference < solver.tolerance:
                break
            x_guess, y_guess = x_new, y_new
            theta_guess, mach_guess = theta_new, mach_new
        else:
            raise RuntimeError("CharacNet interior-point iteration did not converge")

        if x_new <= max(xp, xm) + solver.tolerance:
            raise ValueError("characteristic intersection does not advance downstream")
        return x_new, y_new, theta_new, mach_new

    @staticmethod
    def _boundary_tangent(boundary, x):
        if hasattr(boundary, "tangent_angle"):
            return float(boundary.tangent_angle(x))
        step = 1.0e-6 * max(1.0, abs(x))
        slope = (
            boundary.ordinate(x + step) - boundary.ordinate(x - step)
        ) / (2.0 * step)
        return float(deg.atan(slope))

    def _boundary_point(self, solver, boundary, parent, family,
                        prescribed_invariant=None):
        xp, yp, theta_parent, mach_parent, invariant_parent = parent
        parent_angle = solver.kernel.characteristic_angle(
            theta_parent, mach_parent, family
        )
        char_slope = float(deg.tan(parent_angle))
        wall_y = float(boundary.ordinate(xp))
        wall_angle = self._boundary_tangent(boundary, xp)
        denominator = char_slope - float(deg.tan(wall_angle))
        if abs(denominator) <= solver.tolerance:
            raise ValueError("characteristic is tangent to the boundary")
        x_guess = xp + (wall_y - yp) / denominator
        theta_guess, mach_guess = theta_parent, mach_parent

        for _ in range(solver.max_iterations):
            y_guess = float(boundary.ordinate(x_guess))
            if prescribed_invariant is None:
                theta_wall = self._boundary_tangent(boundary, x_guess)
                invariant = invariant_parent + solver.kernel.source_increment(
                    xp, x_guess, yp, y_guess, theta_guess, mach_guess, family
                )
                theta_new, mach_new = solver.kernel.state_from_wall(
                    theta_wall, invariant, family
                )
            else:
                incoming = invariant_parent + solver.kernel.source_increment(
                    xp, x_guess, yp, y_guess, theta_guess, mach_guess, family
                )
                outgoing = float(prescribed_invariant(x_guess))
                if family == "C+":
                    theta_new, mach_new = solver.kernel.state_from_invariants(
                        incoming, outgoing
                    )
                else:
                    theta_new, mach_new = solver.kernel.state_from_invariants(
                        outgoing, incoming
                    )
            destination_angle = solver.kernel.characteristic_angle(
                theta_new, mach_new, family
            )
            mean_slope = float(deg.tan(0.5 * (parent_angle + destination_angle)))
            residual = yp + mean_slope * (x_guess - xp) - y_guess
            wall_slope = float(deg.tan(self._boundary_tangent(boundary, x_guess)))
            derivative = mean_slope - wall_slope
            if abs(derivative) <= solver.tolerance:
                raise ValueError("characteristic is tangent to the boundary")
            x_new = x_guess - residual / derivative
            difference = max(
                abs(x_new - x_guess), abs(theta_new - theta_guess),
                abs(mach_new - mach_guess),
            )
            if difference < solver.tolerance:
                break
            x_guess = x_new
            theta_guess, mach_guess = theta_new, mach_new
        else:
            raise RuntimeError("CharacNet boundary-point iteration did not converge")

        if x_new <= xp + solver.tolerance:
            raise ValueError("boundary intersection does not advance downstream")
        return x_new, float(boundary.ordinate(x_new)), theta_new, mach_new

    def solve(self, solver, nfront, inlet_y, inlet_state, check=True,
              animate=False):
        """Build ``nfront`` natural characteristic fronts from inlet data."""
        if not isinstance(nfront, (int, np.integer)) or nfront < 2:
            raise ValueError("CharacNet requires nfront to be an integer >= 2")
        if animate is True:
            raise NotImplementedError(
                "built-in animation is only available for VerticalFront; "
                "pass a callback to animate a CharacNet march"
            )
        if animate is not False and animate is not None and not callable(animate):
            raise TypeError("animate must be a boolean or a callable")
        progress = animate if callable(animate) else None

        inlet_y = np.asarray(inlet_y, dtype=float)
        if (
            inlet_y.ndim != 1 or len(inlet_y) < 3
            or np.any(np.diff(inlet_y) <= 0.0)
        ):
            raise ValueError("inlet_y must contain at least three increasing points")
        mach0 = np.broadcast_to(
            np.asarray(inlet_state.Mach, dtype=float), inlet_y.shape
        )
        theta0 = np.broadcast_to(
            np.asarray(inlet_state.angle, dtype=float), inlet_y.shape
        )
        rho0 = np.broadcast_to(
            np.asarray(inlet_state.rho, dtype=float), inlet_y.shape
        )
        p0 = np.broadcast_to(
            np.asarray(inlet_state.p, dtype=float), inlet_y.shape
        )
        if np.any(mach0 <= 1.0):
            raise ValueError("all inlet Mach numbers must be supersonic")
        pt0 = p0 * Is.PtPs_Mach(mach0, solver.gamma)
        rtt0 = (p0 / rho0) * Is.TtTs_Mach(mach0, solver.gamma)
        if check and not np.allclose(pt0, pt0[0], rtol=1.0e-8, atol=1.0e-12):
            raise ValueError("inlet stagnation pressure must be uniform")
        if check and not np.allclose(rtt0, rtt0[0], rtol=1.0e-8, atol=1.0e-12):
            raise ValueError("inlet stagnation temperature must be uniform")

        npoint = len(inlet_y)
        shape = (nfront, npoint)
        eta = (inlet_y - inlet_y[0]) / (inlet_y[-1] - inlet_y[0])
        x = np.full(shape, np.nan)
        y = np.full(shape, np.nan)
        mach = np.full(shape, np.nan)
        theta = np.full(shape, np.nan)
        x[0] = self.x0
        y[0] = inlet_y
        mach[0], theta[0] = mach0, theta0
        cplus = np.full(shape, np.nan)
        cminus = np.full(shape, np.nan)
        cplus[0], cminus[0] = solver.kernel.invariants(theta0, mach0)
        cplus_foot_y = np.full(shape, np.nan)
        cminus_foot_y = np.full(shape, np.nan)
        crossings = []

        if progress is not None:
            progress(0, x[:1], y[:1], cplus_foot_y[:1], cminus_foot_y[:1])

        for station in range(1, nfront):
            if station % 2:
                nvalid = npoint - 1
                for point in range(nvalid):
                    plus_parent = (
                        x[station - 1, point], y[station - 1, point],
                        theta[station - 1, point], mach[station - 1, point],
                        cplus[station - 1, point],
                    )
                    minus_parent = (
                        x[station - 1, point + 1],
                        y[station - 1, point + 1],
                        theta[station - 1, point + 1],
                        mach[station - 1, point + 1],
                        cminus[station - 1, point + 1],
                    )
                    (
                        x[station, point], y[station, point],
                        theta[station, point], mach[station, point],
                    ) = self._interior_point(
                        solver, plus_parent, minus_parent
                    )
                    cplus_foot_y[station, point] = y[station - 1, point]
                    cminus_foot_y[station, point] = y[station - 1, point + 1]
            else:
                nvalid = npoint
                bottom_parent = (
                    x[station - 1, 0], y[station - 1, 0],
                    theta[station - 1, 0], mach[station - 1, 0],
                    cminus[station - 1, 0],
                )
                (
                    x[station, 0], y[station, 0],
                    theta[station, 0], mach[station, 0],
                ) = self._boundary_point(
                    solver, solver.bottom, bottom_parent, "C-"
                )
                cminus_foot_y[station, 0] = y[station - 1, 0]

                for point in range(1, npoint - 1):
                    plus_parent = (
                        x[station - 1, point - 1],
                        y[station - 1, point - 1],
                        theta[station - 1, point - 1],
                        mach[station - 1, point - 1],
                        cplus[station - 1, point - 1],
                    )
                    minus_parent = (
                        x[station - 1, point], y[station - 1, point],
                        theta[station - 1, point], mach[station - 1, point],
                        cminus[station - 1, point],
                    )
                    (
                        x[station, point], y[station, point],
                        theta[station, point], mach[station, point],
                    ) = self._interior_point(
                        solver, plus_parent, minus_parent
                    )
                    cplus_foot_y[station, point] = y[station - 1, point - 1]
                    cminus_foot_y[station, point] = y[station - 1, point]

                top_parent = (
                    x[station - 1, npoint - 2],
                    y[station - 1, npoint - 2],
                    theta[station - 1, npoint - 2],
                    mach[station - 1, npoint - 2],
                    cplus[station - 1, npoint - 2],
                )
                prescribed = (
                    solver.top.cminus_invariant
                    if isinstance(solver.top, NonReflectingBoundary) else None
                )
                (
                    x[station, -1], y[station, -1],
                    theta[station, -1], mach[station, -1],
                ) = self._boundary_point(
                    solver, solver.top, top_parent, "C+", prescribed
                )
                cplus_foot_y[station, -1] = y[station - 1, npoint - 2]

            valid_points = slice(0, nvalid)
            if np.any(np.diff(y[station, valid_points]) <= 0.0):
                raise ValueError(
                    f"CharacNet front ceases to be ordered at front {station}"
                )
            if np.any(mach[station, valid_points] <= 1.0):
                raise ValueError(
                    f"solution ceases to be supersonic at front {station}"
                )
            (
                cplus[station, valid_points],
                cminus[station, valid_points],
            ) = solver.kernel.invariants(
                theta[station, valid_points], mach[station, valid_points]
            )

            if solver.intersection_policy != "ignore":
                for family, feet in (
                    ("C+", cplus_foot_y[station]),
                    ("C-", cminus_foot_y[station]),
                ):
                    valid = np.isfinite(feet) & np.isfinite(x[station])
                    previous_valid = (
                        np.isfinite(x[station - 1])
                        & np.isfinite(y[station - 1])
                    )
                    start_x = np.interp(
                        feet[valid], y[station - 1, previous_valid],
                        x[station - 1, previous_valid],
                    )
                    starts = np.column_stack((start_x, feet[valid]))
                    ends = np.column_stack(
                        (x[station, valid], y[station, valid])
                    )
                    strip_crossings = characteristic_crossings(
                        starts, ends, family
                    )
                    crossings.extend(strip_crossings)
                    if strip_crossings and solver.intersection_policy == "raise":
                        raise CharacteristicIntersectionError(strip_crossings)

            if progress is not None:
                progress(
                    station, x[:station + 1], y[:station + 1],
                    cplus_foot_y[:station + 1],
                    cminus_foot_y[:station + 1],
                )

        rho, p = solver.kernel.thermodynamic_fields(mach, pt0, rtt0, eta)
        return MOCResult(
            x, y, mach, theta, rho, p, cplus_foot_y, cminus_foot_y,
            crossings, solver.geometry, solver.gamma,
        )


class MOC2D:
    """Front-marching MOC solver for planar or axisymmetric supersonic flow.

    Parameters
    ----------
    bottom, top:
        :class:`Wall` objects.  ``top`` may instead be a
        :class:`NonReflectingBoundary`.  In axisymmetric mode ``bottom`` may
        be :meth:`Wall.axis`.
    geometry:
        ``"planar"`` or ``"axisymmetric"``.
    gamma:
        Ratio of specific heats.
    intersection_policy:
        ``"record"`` stores same-family crossings, ``"raise"`` stops at the
        first crossed strip, and ``"ignore"`` disables the diagnostic.
    tolerance, max_iterations:
        Convergence tolerance and iteration limit for characteristic feet.
    kernel:
        Optional :class:`MOCInvariantKernel`.  The default is an
        :class:`IsentropicInvariantKernel` consistent with ``geometry`` and
        ``gamma``.  A replacement can change compatibility relations,
        characteristic directions, source terms, and thermodynamics without
        changing the mesh marcher.
    marcher:
        Geometric marching strategy.  :class:`VerticalFront` is the default;
        :class:`CharacNet` constructs a natural characteristic net instead.
    """

    def __init__(
        self, bottom, top, geometry="planar", gamma=defg._gamma,
        intersection_policy="record", tolerance=1.0e-10, max_iterations=40,
        kernel=None, marcher=None,
    ):
        if geometry not in ("planar", "axisymmetric"):
            raise ValueError("geometry must be 'planar' or 'axisymmetric'")
        if intersection_policy not in ("record", "raise", "ignore"):
            raise ValueError("invalid intersection_policy")
        self.bottom = bottom
        self.top = top
        self.geometry = geometry
        self.gamma = gamma
        self.intersection_policy = intersection_policy
        self.tolerance = tolerance
        self.max_iterations = max_iterations
        self.kernel = kernel or IsentropicInvariantKernel(
            geometry, gamma, tolerance
        )
        self.marcher = VerticalFront() if marcher is None else marcher
        if not callable(getattr(self.marcher, "solve", None)):
            raise TypeError("marcher must provide a solve method")

    def _trace_invariant(self, x0, x1, y, theta, mach, y_previous,
                         invariant_previous, family):
        """Trace one compatibility value back to the previous front.

        The characteristic through the trial point ``(x1, y)`` is locally
        approximated by a straight segment with the direction supplied by
        the physics kernel.  Its intersection (the *foot*) with the previous
        front ``x=x0`` identifies where the incoming C+ or C- information
        originates.  The invariant is linearly interpolated there, then the
        kernel's compatibility-source integral is added.  Fixed-point
        iterations in :meth:`solve` update the trial state and its foot until
        they are mutually consistent.
        """
        alpha = self.kernel.characteristic_angle(theta, mach, family)
        foot = y - (x1 - x0) * deg.tan(alpha)
        if foot < y_previous[0] - self.tolerance or foot > y_previous[-1] + self.tolerance:
            raise ValueError(
                f"{family} foot y={foot:.6g} leaves previous front "
                f"[{y_previous[0]:.6g}, {y_previous[-1]:.6g}]; reduce x spacing"
            )
        value = np.interp(foot, y_previous, invariant_previous)
        value += self.kernel.source_increment(
            x0, x1, foot, y, theta, mach, family
        )
        return value, foot

    def solve(self, stations, inlet_y, inlet_state, check=True, animate=False):
        """Compute a solution with the selected geometric marcher.

        ``stations`` is a one-dimensional array of prescribed axial locations
        for :class:`VerticalFront`, and an integer number of fronts for
        :class:`CharacNet`.
        """
        return self.marcher.solve(
            self, stations, inlet_y, inlet_state, check=check, animate=animate
        )

    def _solve_vertical_front(self, x, inlet_y, inlet_state, check=True,
                              animate=False):
        """March inlet data through the requested axial stations.

        Parameters
        ----------
        x : array_like
            Strictly increasing axial stations at which fronts are computed.
        inlet_y : array_like
            Increasing transverse coordinates of the inlet-front points.
        inlet_state : State2DMach
            Inlet Mach number, flow angle, density, and static pressure;
            scalar fields are broadcast over ``inlet_y``.
        check : bool, optional
            If true (default), require uniform inlet stagnation pressure and
            stagnation temperature.  Set false for nonuniform inlet totals or
            when a replacement kernel provides the appropriate physics.
        animate : bool or callable, optional
            If true, show the points and actual C+/C- segments as each front
            is completed.  The built-in animator displays one point in four
            by default so the characteristic mesh remains visible; this does
            not alter the computed mesh.  Matplotlib is loaded only in this
            mode.  A custom callback may instead be supplied; after each front it receives
            ``(station, x_completed, y_completed, cplus_foot_y_completed,
            cminus_foot_y_completed)``.  The default is false.

        Returns
        -------
        MOCResult
            Flow fields, characteristic feet, and crossing diagnostics.
        """
        x = np.asarray(x, dtype=float)
        inlet_y = np.asarray(inlet_y, dtype=float)
        if x.ndim != 1 or len(x) < 2 or np.any(np.diff(x) <= 0.0):
            raise ValueError("x must be a strictly increasing one-dimensional array")
        if inlet_y.ndim != 1 or len(inlet_y) < 3 or np.any(np.diff(inlet_y) <= 0.0):
            raise ValueError("inlet_y must contain at least three increasing points")
        mach0 = np.broadcast_to(np.asarray(inlet_state.Mach, dtype=float), inlet_y.shape)
        theta0 = np.broadcast_to(np.asarray(inlet_state.angle, dtype=float), inlet_y.shape)
        rho0 = np.broadcast_to(np.asarray(inlet_state.rho, dtype=float), inlet_y.shape)
        p0 = np.broadcast_to(np.asarray(inlet_state.p, dtype=float), inlet_y.shape)
        if np.any(mach0 <= 1.0):
            raise ValueError("all inlet Mach numbers must be supersonic")
        pt0 = p0 * Is.PtPs_Mach(mach0, self.gamma)
        rtt0 = (p0 / rho0) * Is.TtTs_Mach(mach0, self.gamma)
        if check and not np.allclose(pt0, pt0[0], rtol=1.0e-8, atol=1.0e-12):
            raise ValueError("inlet stagnation pressure must be uniform")
        if check and not np.allclose(rtt0, rtt0[0], rtol=1.0e-8, atol=1.0e-12):
            raise ValueError("inlet stagnation temperature must be uniform")

        nstation, npoint = len(x), len(inlet_y)
        eta = (inlet_y - inlet_y[0]) / (inlet_y[-1] - inlet_y[0])
        y = np.empty((nstation, npoint))
        mach = np.empty_like(y)
        theta = np.empty_like(y)
        y[0] = inlet_y
        mach[0], theta[0] = mach0, theta0
        cplus = np.empty_like(y)
        cminus = np.empty_like(y)
        cplus[0], cminus[0] = self.kernel.invariants(theta0, mach0)
        cplus_foot_y = np.full_like(y, np.nan)
        cminus_foot_y = np.full_like(y, np.nan)
        crossings = []

        if animate is True:
            from aerokit.moc.plot import MOCProgressAnimator
            progress = MOCProgressAnimator(x, self.bottom, self.top)
        elif animate is False or animate is None:
            progress = None
        elif callable(animate):
            progress = animate
        else:
            raise TypeError("animate must be a boolean or a callable")
        if progress is not None:
            progress(0, x[:1], y[:1], cplus_foot_y[:1], cminus_foot_y[:1])

        for station in range(1, nstation):
            y_bottom = float(self.bottom.ordinate(x[station]))
            y_top = float(self.top.ordinate(x[station]))
            if y_top <= y_bottom:
                raise ValueError(f"walls overlap at x={x[station]:.6g}")
            y[station] = y_bottom + eta * (y_top - y_bottom)
            k_cplus_previous = cplus[station - 1]
            k_cminus_previous = cminus[station - 1]
            plus_feet = np.empty(npoint)
            minus_feet = np.empty(npoint)

            # Bottom wall (or symmetry axis): C- supplies the incoming datum.
            theta[station, 0] = float(self.bottom.tangent_angle(x[station]))
            mach_guess = mach[station - 1, 0]
            k_minus, minus_feet[0] = self._trace_invariant(
                x[station - 1], x[station], y[station, 0], theta[station, 0],
                mach_guess, y[station - 1], k_cminus_previous, "C-"
            )
            theta[station, 0], mach[station, 0] = self.kernel.state_from_wall(
                theta[station, 0], k_minus, "C-"
            )
            cplus[station, 0], cminus[station, 0] = self.kernel.invariants(
                theta[station, 0], mach[station, 0]
            )
            plus_feet[0] = np.nan

            # Interior points receive one invariant from each family.
            for point in range(1, npoint - 1):
                theta_guess = theta[station - 1, point]
                mach_guess = mach[station - 1, point]
                for _ in range(self.max_iterations):
                    k_plus, plus_foot = self._trace_invariant(
                        x[station - 1], x[station], y[station, point],
                        theta_guess, mach_guess, y[station - 1],
                        k_cplus_previous, "C+"
                    )
                    k_minus, minus_foot = self._trace_invariant(
                        x[station - 1], x[station], y[station, point],
                        theta_guess, mach_guess, y[station - 1],
                        k_cminus_previous, "C-"
                    )
                    theta_new, mach_new = self.kernel.state_from_invariants(
                        k_plus, k_minus
                    )
                    if max(abs(theta_new - theta_guess), abs(mach_new - mach_guess)) < self.tolerance:
                        break
                    theta_guess, mach_guess = theta_new, mach_new
                else:
                    raise RuntimeError(f"MOC iteration did not converge at station {station}, point {point}")
                theta[station, point], mach[station, point] = theta_new, mach_new
                cplus[station, point], cminus[station, point] = self.kernel.invariants(
                    theta_new, mach_new
                )
                plus_feet[point], minus_feet[point] = plus_foot, minus_foot

            # At a solid top wall, impose tangency.  At a nonreflecting top
            # boundary, prescribe the outgoing C- invariant and combine it
            # with the C+ invariant arriving from the interior.
            if isinstance(self.top, NonReflectingBoundary):
                k_minus = float(self.top.cminus_invariant(x[station]))
                theta_guess = theta[station - 1, -1]
                mach_guess = mach[station - 1, -1]
                for _ in range(self.max_iterations):
                    k_plus, plus_foot = self._trace_invariant(
                        x[station - 1], x[station], y[station, -1],
                        theta_guess, mach_guess, y[station - 1],
                        k_cplus_previous, "C+"
                    )
                    theta_new, mach_new = self.kernel.state_from_invariants(
                        k_plus, k_minus
                    )
                    if max(
                        abs(theta_new - theta_guess),
                        abs(mach_new - mach_guess),
                    ) < self.tolerance:
                        break
                    theta_guess, mach_guess = theta_new, mach_new
                else:
                    raise RuntimeError(
                        f"MOC iteration did not converge at top boundary, station {station}"
                    )
                theta[station, -1], mach[station, -1] = theta_new, mach_new
                cplus[station, -1], cminus[station, -1] = self.kernel.invariants(
                    theta_new, mach_new
                )
                plus_feet[-1] = plus_foot
            else:
                theta[station, -1] = float(self.top.tangent_angle(x[station]))
                mach_guess = mach[station - 1, -1]
                k_plus, plus_feet[-1] = self._trace_invariant(
                    x[station - 1], x[station], y[station, -1],
                    theta[station, -1], mach_guess, y[station - 1],
                    k_cplus_previous, "C+"
                )
                theta[station, -1], mach[station, -1] = self.kernel.state_from_wall(
                    theta[station, -1], k_plus, "C+"
                )
                cplus[station, -1], cminus[station, -1] = self.kernel.invariants(
                    theta[station, -1], mach[station, -1]
                )
            minus_feet[-1] = np.nan
            if np.any(mach[station] <= 1.0):
                raise ValueError(f"solution ceases to be supersonic at station {station}")

            if self.intersection_policy != "ignore":
                plus_valid = np.isfinite(plus_feet)
                minus_valid = np.isfinite(minus_feet)
                plus_starts = np.column_stack(
                    (np.full(np.count_nonzero(plus_valid), x[station - 1]), plus_feet[plus_valid])
                )
                minus_starts = np.column_stack(
                    (np.full(np.count_nonzero(minus_valid), x[station - 1]), minus_feet[minus_valid])
                )
                plus_ends = np.column_stack(
                    (np.full(np.count_nonzero(plus_valid), x[station]), y[station, plus_valid])
                )
                minus_ends = np.column_stack(
                    (np.full(np.count_nonzero(minus_valid), x[station]), y[station, minus_valid])
                )
                strip_crossings = characteristic_crossings(plus_starts, plus_ends, "C+")
                strip_crossings += characteristic_crossings(minus_starts, minus_ends, "C-")
                crossings.extend(strip_crossings)
                if strip_crossings and self.intersection_policy == "raise":
                    raise CharacteristicIntersectionError(strip_crossings)
            cplus_foot_y[station] = plus_feet
            cminus_foot_y[station] = minus_feet
            if progress is not None:
                progress(
                    station, x[:station + 1], y[:station + 1],
                    cplus_foot_y[:station + 1],
                    cminus_foot_y[:station + 1],
                )

        rho, p = self.kernel.thermodynamic_fields(mach, pt0, rtt0, eta)
        return MOCResult(
            x, y, mach, theta, rho, p, cplus_foot_y, cminus_foot_y,
            crossings, self.geometry, self.gamma
        )


class MOC2DAxi(MOC2D):
    """Axisymmetric specialization with a symmetry-axis bottom boundary."""

    def __init__(self, top, bottom=None, **kwargs):
        super().__init__(
            Wall.axis() if bottom is None else bottom,
            top,
            geometry="axisymmetric",
            **kwargs,
        )
