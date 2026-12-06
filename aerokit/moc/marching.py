"""Geometric marching strategies for method-of-characteristics solvers."""

import numpy as np

from aerokit.aero import Isentropic as Is
from aerokit.aero import degree as deg

from ._core import MOCResult, NonReflectingBoundary, characteristic_crossings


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
    x_stop : float, optional
        Stop after the first boundary-inclusive front lying entirely at or
        downstream of this coordinate.  The front count passed to
        :meth:`MOC2D.solve` then acts as a safety limit.
    iteration_policy : {"raise", "accept"}, optional
        On reaching the local iteration limit without convergence, either
        raise an error (default) or accept the last iterate. Accepted nodes are
        recorded in ``MOCResult.unconverged``. Geometric and physical validity
        checks still apply; accepting an iterate does not guarantee accuracy.
    """

    def __init__(self, x0=0.0, x_stop=None, iteration_policy="raise"):
        self.x0 = float(x0)
        self.x_stop = None if x_stop is None else float(x_stop)
        if self.x_stop is not None and self.x_stop <= self.x0:
            raise ValueError("x_stop must be downstream of x0")
        if iteration_policy not in ("raise", "accept"):
            raise ValueError("iteration_policy must be 'raise' or 'accept'")
        self.iteration_policy = iteration_policy
        self._unconverged = []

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

        converged = False
        for iteration_count in range(1, solver.max_iterations + 1):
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
                xp, x_new, yp, y_new, 0.5 * (theta_plus + theta_guess),
                0.5 * (mach_plus + mach_guess), "C+"
            )
            k_minus = k_minus_parent + solver.kernel.source_increment(
                xm, x_new, ym, y_new, 0.5 * (theta_minus + theta_guess),
                0.5 * (mach_minus + mach_guess), "C-"
            )
            theta_new, mach_new = solver.kernel.state_from_invariants(
                k_plus, k_minus
            )
            difference = max(
                abs(x_new - x_guess), abs(y_new - y_guess),
                abs(theta_new - theta_guess), abs(mach_new - mach_guess),
            )
            if difference < solver.tolerance:
                converged = True
                break
            x_guess, y_guess = x_new, y_new
            theta_guess, mach_guess = theta_new, mach_new
        else:
            if self.iteration_policy == "raise":
                raise RuntimeError("CharacNet interior-point iteration did not converge")

        if not np.all(np.isfinite([x_new, y_new, theta_new, mach_new, difference])):
            raise ValueError("non-finite CharacNet interior-point iterate")
        if x_new <= max(xp, xm) + solver.tolerance:
            raise ValueError("characteristic intersection does not advance downstream")
        if not converged:
            self._unconverged.append(dict(kind="interior", x=x_new, y=y_new,
                                          residual=difference, iterations=iteration_count))
        return x_new, y_new, theta_new, mach_new, iteration_count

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

        converged = False
        for iteration_count in range(1, solver.max_iterations + 1):
            y_guess = float(boundary.ordinate(x_guess))
            if prescribed_invariant is None:
                theta_wall = self._boundary_tangent(boundary, x_guess)
                invariant = invariant_parent + solver.kernel.source_increment(
                    xp, x_guess, yp, y_guess, 0.5 * (theta_parent + theta_guess),
                    0.5 * (mach_parent + mach_guess), family
                )
                theta_new, mach_new = solver.kernel.state_from_wall(
                    theta_wall, invariant, family
                )
            else:
                incoming = invariant_parent + solver.kernel.source_increment(
                    xp, x_guess, yp, y_guess, 0.5 * (theta_parent + theta_guess),
                    0.5 * (mach_parent + mach_guess), family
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
                converged = True
                break
            x_guess = x_new
            theta_guess, mach_guess = theta_new, mach_new
        else:
            if self.iteration_policy == "raise":
                raise RuntimeError("CharacNet boundary-point iteration did not converge")

        if not np.all(np.isfinite([x_new, theta_new, mach_new, difference])):
            raise ValueError("non-finite CharacNet boundary-point iterate")
        if x_new <= xp + solver.tolerance:
            raise ValueError("boundary intersection does not advance downstream")
        if not converged:
            self._unconverged.append(dict(kind="boundary", x=x_new,
                                          y=float(boundary.ordinate(x_new)),
                                          residual=difference, iterations=iteration_count))
        return x_new, float(boundary.ordinate(x_new)), theta_new, mach_new, iteration_count

    def solve(self, solver, nfront, inlet_y, inlet_state, check=True,
              animate=False):
        """Build up to ``nfront`` natural characteristic fronts."""
        self._unconverged = []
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
        iterations = np.full(shape, -1, dtype=int)
        crossings = []

        if progress is not None:
            progress(0, x[:1], y[:1], cplus_foot_y[:1], cminus_foot_y[:1])

        reached_x_stop = False
        ncomputed = nfront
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
                        theta[station, point], mach[station, point], iterations[station, point],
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
                    theta[station, 0], mach[station, 0], iterations[station, 0],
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
                        theta[station, point], mach[station, point], iterations[station, point],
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
                    theta[station, -1], mach[station, -1], iterations[station, -1],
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

            if (
                self.x_stop is not None
                and station % 2 == 0
                and np.min(x[station]) >= self.x_stop
            ):
                reached_x_stop = True
                ncomputed = station + 1
                break

        if self.x_stop is not None and not reached_x_stop:
            raise RuntimeError(
                f"CharacNet did not reach x_stop={self.x_stop:.6g} "
                f"within {nfront} fronts"
            )

        x = x[:ncomputed]
        y = y[:ncomputed]
        mach = mach[:ncomputed]
        theta = theta[:ncomputed]
        cplus_foot_y = cplus_foot_y[:ncomputed]
        cminus_foot_y = cminus_foot_y[:ncomputed]
        iterations = iterations[:ncomputed]

        rho, p = solver.kernel.thermodynamic_fields(mach, pt0, rtt0, eta)
        return MOCResult(
            x, y, mach, theta, rho, p, cplus_foot_y, cminus_foot_y,
            crossings, solver.geometry, solver.gamma, iterations,
            unconverged=list(self._unconverged),
        )


__all__ = ["CharacNet", "VerticalFront"]
