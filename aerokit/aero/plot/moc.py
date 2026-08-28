"""Plotting utilities for steady method-of-characteristics solutions."""

import numpy as np


class MOCProgressAnimator:
    """Live display of completed MOC points and C+/C- marching segments.

    The object is callable with the progress-callback signature accepted by
    :meth:`aerokit.aero.MOC.MOC2D.solve`.  Matplotlib is imported only when an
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


def characteristic_paths(result, family, station_skip=8, point_skip=4):
    """Reconstruct continuous characteristic paths by backtracking foot maps.

    Paths are seeded on the outlet and on the boundary through which the
    selected family leaves the domain.  Unlike plotting isolated marching
    segments, this follows each family through interpolation between fronts.
    """
    if family not in ("C+", "C-"):
        raise ValueError("family must be 'C+' or 'C-'")
    feet = result.cplus_foot_y if family == "C+" else result.cminus_foot_y
    nstation, npoint = result.y.shape
    seeds = [
        (nstation - 1, point)
        for point in range(0, npoint, point_skip)
    ]
    if seeds[-1][1] != npoint - 1:
        seeds.append((nstation - 1, npoint - 1))
    boundary_point = npoint - 1 if family == "C+" else 0
    seeds.extend(
        (station, boundary_point)
        for station in range(station_skip, nstation, station_skip)
    )

    paths = []
    for station, point in dict.fromkeys(seeds):
        x_path = [result.x[station]]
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
            x_path.append(result.x[current_station - 1])
            y_path.append(previous_y)
            current_y = previous_y
        if len(x_path) > 1:
            paths.append((np.asarray(x_path), np.asarray(y_path)))
    return paths


def plot_characteristic_mesh(ax, result, station_skip=1, point_skip=1,
                             linewidth=0.45, alpha=0.55):
    """Draw reconstructed continuous C+ and C- characteristic families.

    Parameters
    ----------
    ax:
        Matplotlib axes receiving the characteristic segments.
    result:
        An :class:`aerokit.aero.MOC.MOCResult` instance.
    station_skip, point_skip:
        Sampling strides used to keep dense meshes legible.
    linewidth, alpha:
        Matplotlib line styling applied to both characteristic families.
    """
    styles = {
        "C+": ("tab:red", r"$C^+$"),
        "C-": ("tab:blue", r"$C^-$"),
    }
    for family, (color, label) in styles.items():
        for x_path, y_path in characteristic_paths(
            result, family, station_skip=station_skip,
            point_skip=point_skip,
        ):
            ax.plot(
                x_path, y_path, color=color, linewidth=linewidth,
                alpha=alpha, label=label,
            )
            label = None
    return ax
