"""Plotting utilities for steady method-of-characteristics solutions."""

import numpy as np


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
