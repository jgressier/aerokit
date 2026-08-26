"""Plotting utilities for steady method-of-characteristics solutions."""

import numpy as np


def plot_characteristic_mesh(ax, result, station_skip=1, point_skip=1,
                             linewidth=0.45, alpha=0.55):
    """Draw the traced C+ and C- segments stored in an MOC result.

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
    cplus_label = r"$C^+$"
    cminus_label = r"$C^-$"
    for station in range(1, len(result.x), station_skip):
        previous_x = result.x[station - 1]
        current_x = result.x[station]
        for point in range(0, result.y.shape[1], point_skip):
            plus_foot = result.cplus_foot_y[station, point]
            if np.isfinite(plus_foot):
                ax.plot(
                    (previous_x, current_x),
                    (plus_foot, result.y[station, point]),
                    color="tab:red", linewidth=linewidth, alpha=alpha,
                    label=cplus_label,
                )
                cplus_label = None
            minus_foot = result.cminus_foot_y[station, point]
            if np.isfinite(minus_foot):
                ax.plot(
                    (previous_x, current_x),
                    (minus_foot, result.y[station, point]),
                    color="tab:blue", linewidth=linewidth, alpha=alpha,
                    label=cminus_label,
                )
                cminus_label = None
    return ax
