"""Plotting utilities for steady method-of-characteristics solutions."""

import numpy as np

from aerokit.aero import degree as deg
from aerokit.aero.plot.defaultstyle import sty_carac, sty_flow

__all__ = [
    "CharacteristicFlow",
    "MOCProgressAnimator",
    "SimpleWaveFlow",
    "characteristic_paths",
    "integrate_path",
    "plot_characteristic_mesh",
    "plot_path",
    "plot_simple_wave",
]


class CharacteristicFlow:
    """Template for a 2-D flow direction field used to trace paths.

    Subclasses implement :meth:`directions` and return a mapping containing
    the angles, in degrees, of ``"streamline"``, ``"C+"``, and ``"C-"`` at
    a physical point.  Instances are callable so they can be passed directly
    to :func:`integrate_path` and :func:`plot_path`.
    """

    def directions(self, x, y):
        """Return path angles at ``(x, y)`` in degrees."""
        raise NotImplementedError

    def __call__(self, x, y):
        return self.directions(x, y)


class SimpleWaveFlow(CharacteristicFlow):
    """Direction field backed by a planar analytic simple wave."""

    def __init__(self, wave, strict=False, branch=None):
        self.wave = wave
        self.strict = strict
        self.branch = branch

    def directions(self, x, y):
        state = self.wave.vertical_profile(
            x, np.asarray([y], dtype=float), strict=self.strict,
            branch=self.branch,
        )
        mach = state["mach"][0]
        theta = state["angle"][0]
        mu = deg.asin(1.0 / mach)
        return {
            "streamline": theta,
            "C+": theta + mu,
            "C-": theta - mu,
        }


def _path_angle(flow, x, y, family):
    directions = flow(x, y)
    key = "streamline" if family == "ang" else family
    if key not in ("streamline", "C+", "C-"):
        raise ValueError("family must be 'streamline', 'ang', 'C+', or 'C-'")
    try:
        return directions[key]
    except KeyError as error:
        raise KeyError(f"flow direction field does not define {key!r}") from error


def integrate_path(flow, start, family="streamline", s_range=(0.0, 1.0),
                   npoint=100):
    """Integrate a streamline or characteristic through ``start``.

    ``flow`` may be a :class:`CharacteristicFlow` or any callable accepting
    ``(x, y)`` and returning the same direction mapping.  ``s_range`` gives
    signed distances from the starting point and must bracket zero.  A
    midpoint (second-order Runge--Kutta) step is used in both directions.
    """
    if not isinstance(npoint, (int, np.integer)) or npoint < 1:
        raise ValueError("npoint must be a positive integer")
    start = np.asarray(start, dtype=float)
    if start.shape != (2,):
        raise ValueError("start must be an (x, y) coordinate pair")
    smin, smax = map(float, s_range)
    if smin > 0.0 or smax < 0.0 or smax <= smin:
        raise ValueError("s_range must increase and bracket zero")

    nforward = int(npoint * smax / (smax - smin))
    nbackward = npoint - nforward
    x_path = np.empty(npoint + 1)
    y_path = np.empty(npoint + 1)
    x_path[nbackward], y_path[nbackward] = start

    def advance(x, y, ds):
        angle = _path_angle(flow, x, y, family)
        xmid = x + 0.5 * ds * deg.cos(angle)
        ymid = y + 0.5 * ds * deg.sin(angle)
        angle = _path_angle(flow, xmid, ymid, family)
        return x + ds * deg.cos(angle), y + ds * deg.sin(angle)

    x, y = start
    if nbackward:
        ds = smin / nbackward
        for index in range(nbackward):
            x, y = advance(x, y, ds)
            output = nbackward - index - 1
            x_path[output], y_path[output] = x, y

    x, y = start
    if nforward:
        ds = smax / nforward
        for index in range(nforward):
            x, y = advance(x, y, ds)
            output = nbackward + index + 1
            x_path[output], y_path[output] = x, y
    return x_path, y_path


def plot_path(ax, flow, start, family="streamline", s_range=(0.0, 1.0),
              npoint=100, **style):
    """Integrate and draw one streamline or characteristic path."""
    x, y = integrate_path(flow, start, family, s_range, npoint)
    default = sty_flow if family in ("streamline", "ang") else sty_carac
    line, = ax.plot(x, y, **{**default, **style})
    return line


def plot_simple_wave(ax, wave, x_end, **style):
    """Draw the straight C+ rays of a planar simple wave.

    ``wave`` is normally an
    :class:`aerokit.moc.PlanarSimpleWave`.  The function uses the
    package characteristic style by default and returns the Matplotlib line
    collection, so notebooks do not need to loop over individual rays.
    """
    from matplotlib.collections import LineCollection

    x0, y0, x1, y1 = wave.rays(x_end)
    x1 = np.broadcast_to(x1, np.shape(y1))
    downstream = x1 >= x0
    segments = np.stack(
        (
            np.column_stack((x0[downstream], y0[downstream])),
            np.column_stack((x1[downstream], y1[downstream])),
        ),
        axis=1,
    )
    line_style = {**sty_carac, **style}
    # LineCollection uses plural property names for these two common styles.
    color = line_style.pop("color", None)
    if "colors" not in line_style:
        line_style["colors"] = color
    linewidth = line_style.pop("linewidth", None)
    if "linewidths" not in line_style:
        line_style["linewidths"] = linewidth
    collection = LineCollection(segments, **line_style)
    ax.add_collection(collection)
    return collection


class MOCProgressAnimator:
    """Live display of completed MOC points and C+/C- marching segments.

    The object is callable with the progress-callback signature accepted by
    :meth:`aerokit.moc.MOC2D.solve`.  Matplotlib is imported only when an
    animator is constructed, keeping it outside the numerical solver path.
    """

    def __init__(self, x, bottom, top, pause=0.01, point_skip=4, ax=None):
        """Initialize the live plot.

        ``point_skip`` displays one point out of every requested number on
        each front.  It affects markers only: all C+/C- segments remain
        visible and the numerical solution is unchanged.
        """
        from matplotlib import pyplot as plt
        from matplotlib.collections import LineCollection

        if not isinstance(point_skip, (int, np.integer)) or point_skip < 1:
            raise ValueError("point_skip must be a positive integer")
        self._plt = plt
        self.pause = pause
        self.point_skip = point_skip
        if ax is None:
            _, ax = plt.subplots()
        self.ax = ax
        x = np.asarray(x, dtype=float)
        self.nstation = len(x)
        ax.plot(x, bottom.ordinate(x), "k-", linewidth=1.5)
        ax.plot(x, top.ordinate(x), "k-", linewidth=1.5)
        self.points = ax.scatter([], [], s=8, color="0.15", zorder=3)
        self.cplus = LineCollection(
            [], colors="tab:red", linewidths=0.55, alpha=0.65,
            label=r"$C^+$",
        )
        self.cminus = LineCollection(
            [], colors="tab:blue", linewidths=0.55, alpha=0.65,
            label=r"$C^-$",
        )
        ax.add_collection(self.cplus)
        ax.add_collection(self.cminus)
        ax.set(xlabel="x", ylabel="y", title="MOC front marching")
        ax.set_xlim(x[0], x[-1])
        wall_y = np.concatenate((bottom.ordinate(x), top.ordinate(x)))
        margin = 0.03 * max(np.ptp(wall_y), 1.0)
        ax.set_ylim(np.min(wall_y) - margin, np.max(wall_y) + margin)
        ax.set_aspect("equal", adjustable="box")
        ax.legend()
        self._plus_segments = []
        self._minus_segments = []

    def __call__(self, station, x, y, cplus_foot_y, cminus_foot_y):
        """Append one completed front to the live plot."""
        point_indices = np.arange(0, y.shape[1], self.point_skip)
        if point_indices[-1] != y.shape[1] - 1:
            point_indices = np.append(point_indices, y.shape[1] - 1)
        displayed_y = y[:, point_indices]
        points_x = np.repeat(
            np.asarray(x)[:, None], displayed_y.shape[1], axis=1
        )
        self.points.set_offsets(
            np.column_stack((points_x.ravel(), displayed_y.ravel()))
        )
        if station > 0:
            for feet, segments in (
                (cplus_foot_y[station], self._plus_segments),
                (cminus_foot_y[station], self._minus_segments),
            ):
                valid = np.isfinite(feet)
                segments.extend(
                    [(x[-2], foot), (x[-1], end)]
                    for foot, end in zip(feet[valid], y[station, valid])
                )
            self.cplus.set_segments(self._plus_segments)
            self.cminus.set_segments(self._minus_segments)
        self.ax.set_title(
            f"MOC front marching: station {station + 1}/{self.nstation}"
        )
        self.ax.figure.canvas.draw_idle()
        if self.pause > 0.0:
            self._plt.pause(self.pause)
        else:
            # Useful for noninteractive backends and frame-by-frame exporters.
            self.ax.figure.canvas.draw()


def characteristic_paths(result, family, station_skip=8, point_skip=4,
                         wall_seed_count=None):
    """Reconstruct continuous characteristic paths by backtracking foot maps.

    Paths are seeded on the outlet and on the boundary through which the
    selected family leaves the domain.  Unlike plotting isolated marching
    segments, this follows each family through interpolation between fronts.
    """
    if family not in ("C+", "C-"):
        raise ValueError("family must be 'C+' or 'C-'")
    feet = result.cplus_foot_y if family == "C+" else result.cminus_foot_y
    x_grid = result.x_grid
    nstation, npoint = result.y.shape
    outlet_points = np.flatnonzero(
        np.isfinite(x_grid[-1]) & np.isfinite(result.y[-1])
    )
    seeds = [
        (nstation - 1, point) for point in outlet_points[::point_skip]
    ]
    if seeds and seeds[-1][1] != outlet_points[-1]:
        seeds.append((nstation - 1, outlet_points[-1]))
    boundary_point = npoint - 1 if family == "C+" else 0
    if wall_seed_count is None:
        boundary_stations = range(station_skip, nstation, station_skip)
    else:
        if not isinstance(wall_seed_count, (int, np.integer)) or wall_seed_count < 1:
            raise ValueError("wall_seed_count must be a positive integer")
        valid_stations = np.flatnonzero(np.isfinite(x_grid[:, boundary_point]))
        boundary_x = x_grid[valid_stations, boundary_point]
        targets = np.linspace(boundary_x[0], boundary_x[-1], wall_seed_count + 2)[1:-1]
        boundary_stations = np.unique([
            valid_stations[np.argmin(np.abs(boundary_x - target))]
            for target in targets
        ])
    seeds.extend(
        (station, boundary_point)
        for station in boundary_stations
        if np.isfinite(x_grid[station, boundary_point])
    )

    paths = []
    for station, point in dict.fromkeys(seeds):
        x_path = [x_grid[station, point]]
        y_path = [result.y[station, point]]
        current_y = y_path[0]
        for current_station in range(station, 0, -1):
            valid = np.isfinite(feet[current_station])
            front_y = result.y[current_station, valid]
            if (
                len(front_y) < 2
                or current_y < front_y[0]
                or current_y > front_y[-1]
            ):
                break
            previous_y = np.interp(
                current_y, front_y, feet[current_station, valid]
            )
            previous_valid = (
                np.isfinite(result.y[current_station - 1])
                & np.isfinite(x_grid[current_station - 1])
            )
            previous_x = np.interp(
                previous_y,
                result.y[current_station - 1, previous_valid],
                x_grid[current_station - 1, previous_valid],
            )
            x_path.append(previous_x)
            y_path.append(previous_y)
            current_y = previous_y
        if len(x_path) > 1:
            paths.append((np.asarray(x_path), np.asarray(y_path)))
    return paths


def plot_characteristic_mesh(ax, result, station_skip=1, point_skip=1,
                             linewidth=0.45, alpha=0.55, wall_seed_count=None):
    """Draw reconstructed continuous C+ and C- characteristic families.

    Parameters
    ----------
    ax:
        Matplotlib axes receiving the characteristic segments.
    result:
        An :class:`aerokit.moc.MOCResult` instance.
    station_skip, point_skip:
        Sampling strides used to keep dense meshes legible.
    linewidth, alpha:
        Matplotlib line styling applied to both characteristic families.
    wall_seed_count:
        If provided, seed this many paths approximately uniformly in physical
        x on each outgoing wall instead of using ``station_skip``.
    """
    styles = {
        "C+": ("tab:red", r"$C^+$"),
        "C-": ("tab:blue", r"$C^-$"),
    }
    for family, (color, label) in styles.items():
        for x_path, y_path in characteristic_paths(
            result, family, station_skip=station_skip,
            point_skip=point_skip, wall_seed_count=wall_seed_count,
        ):
            ax.plot(
                x_path, y_path, color=color, linewidth=linewidth,
                alpha=alpha, label=label,
            )
            label = None
    return ax
