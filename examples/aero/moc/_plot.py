"""Shared plotting helpers for the MOC validation examples."""

import matplotlib.pyplot as plt
import numpy as np

from aerokit.aero.plot.moc import plot_characteristic_mesh


def plot_mach_field(ax, result, title):
    """Draw a Mach field with a perceptually uniform colormap."""
    x_grid = np.broadcast_to(result.x[:, None], result.y.shape)
    mach_min = np.min(result.mach)
    mach_max = np.max(result.mach)
    if np.isclose(mach_min, mach_max):
        levels = np.linspace(mach_min - 0.01, mach_max + 0.01, 3)
    else:
        levels = np.linspace(mach_min, mach_max, 24)
    contour = ax.contourf(
        x_grid, result.y, result.mach, levels=levels, cmap="viridis"
    )
    ax.plot(result.x, result.y[:, 0], "k-", linewidth=1.8)
    ax.plot(result.x, result.y[:, -1], "k-", linewidth=1.8)
    ax.set(title=title, xlabel="x", ylabel="y")
    ax.set_aspect("equal", adjustable="box")
    plt.colorbar(contour, ax=ax, label="Mach number")


def plot_mesh(ax, result, title="Characteristic mesh", point_skip=4,
              equal_aspect=True):
    """Draw C+ and C- as a dedicated, high-contrast mesh panel."""
    plot_characteristic_mesh(
        ax, result, station_skip=8, point_skip=point_skip,
        linewidth=0.65, alpha=0.8,
    )
    ax.plot(result.x, result.y[:, 0], "k-", linewidth=2.0, label="bottom wall")
    ax.plot(result.x, result.y[:, -1], "k-", linewidth=2.0, label="top wall")
    ax.set(title=title, xlabel="x", ylabel="y")
    ax.set_aspect("equal", adjustable="box")
    ax.legend(loc="best")
    ax.grid(alpha=0.2)
