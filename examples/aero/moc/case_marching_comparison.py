"""Compare prescribed vertical fronts with a natural characteristic net.

``VerticalFront`` is convenient when values are required at prescribed axial
sections.  Its rectangular mesh makes section averages inexpensive, but every
new point interpolates both invariants on the previous front and the axial step
must be sufficiently small.

``CharacNet`` places nodes at direct C+/C- intersections.  It avoids invariant
interpolation and adapts its axial spacing, but produces staggered, nonvertical
fronts.  Comparisons on fixed sections therefore require physical-space
interpolation.  Equal-index lines are not streamlines, so nonuniform entropy or
stagnation profiles would additionally require streamline transport.
"""

from pathlib import Path
from time import process_time
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[3]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import MassFlow
from aerokit.aero import degree as deg
from aerokit.aero.model2D import State2DMach
from aerokit.moc import (
    CharacNet,
    MOC2D,
    VerticalFront,
    Wall,
    interpolate_mesh,
)
from aerokit.moc.plot import plot_characteristic_mesh


LENGTH = 4.0
INLET_HEIGHT = 1.0
OUTLET_HEIGHT = 1.4
TRANSITION_CENTER = 0.5 * LENGTH
TRANSITION_WIDTH = 0.75
INLET_MACH = 1.6


def nozzle_geometry():
    """Return the normalized arctangent nozzle height and both walls."""
    atan_inlet = np.arctan(-TRANSITION_CENTER / TRANSITION_WIDTH)
    atan_outlet = np.arctan(
        (LENGTH - TRANSITION_CENTER) / TRANSITION_WIDTH
    )
    atan_range = atan_outlet - atan_inlet

    def height(x):
        scaled_x = (np.asarray(x) - TRANSITION_CENTER) / TRANSITION_WIDTH
        transition = (np.arctan(scaled_x) - atan_inlet) / atan_range
        return INLET_HEIGHT + (OUTLET_HEIGHT - INLET_HEIGHT) * transition

    def height_derivative(x):
        scaled_x = (np.asarray(x) - TRANSITION_CENTER) / TRANSITION_WIDTH
        transition_derivative = 1.0 / (
            TRANSITION_WIDTH * atan_range * (1.0 + scaled_x**2)
        )
        return (OUTLET_HEIGHT - INLET_HEIGHT) * transition_derivative

    bottom = Wall(
        lambda x: -0.5 * height(x),
        lambda x: deg.atan(-0.5 * height_derivative(x)),
    )
    top = Wall(
        lambda x: 0.5 * height(x),
        lambda x: deg.atan(0.5 * height_derivative(x)),
    )
    return height, bottom, top


def solve_comparison(nstation=401, nfront=431, npoint=81):
    """Solve the same nozzle with both geometric marching kernels."""
    height, bottom, top = nozzle_geometry()
    inlet_y = np.linspace(-0.5 * INLET_HEIGHT, 0.5 * INLET_HEIGHT, npoint)
    inlet = State2DMach(Mach=INLET_MACH)

    start = process_time()
    vertical = MOC2D(
        bottom, top, marcher=VerticalFront(), intersection_policy="ignore"
    ).solve(np.linspace(0.0, LENGTH, nstation), inlet_y, inlet)
    vertical_time = process_time() - start

    start = process_time()
    natural = MOC2D(
        bottom, top, marcher=CharacNet(), intersection_policy="ignore"
    ).solve(nfront, inlet_y, inlet)
    natural_time = process_time() - start
    return height, bottom, top, vertical, natural, vertical_time, natural_time


def compare_on_vertical_sections(height, vertical, natural, nstation=161,
                                 npoint=81):
    """Interpolate both solutions onto common vertical sections."""
    x = np.linspace(0.0, LENGTH, nstation)
    eta = np.linspace(-0.5, 0.5, npoint)
    y = height(x)[:, None] * eta[None, :]
    x_grid = np.broadcast_to(x[:, None], y.shape)
    vertical_mach = interpolate_mesh(
        vertical, x_grid, y, fields=("mach",)
    )["mach"]
    natural_mach = interpolate_mesh(
        natural, x_grid, y, fields=("mach",)
    )["mach"]

    def section_average(field):
        integral = np.sum(
            0.5 * (field[:, 1:] + field[:, :-1]) * np.diff(y, axis=1),
            axis=1,
        )
        return integral / (y[:, -1] - y[:, 0])

    sigma_inlet = MassFlow.Sigma_Mach(INLET_MACH)
    quasi_1d = MassFlow.MachSup_Sigma(
        sigma_inlet * height(x) / height(0.0)
    )
    return {
        "x": x,
        "x_grid": x_grid,
        "y": y,
        "vertical_mach": vertical_mach,
        "natural_mach": natural_mach,
        "vertical_mean": section_average(vertical_mach),
        "natural_mean": section_average(natural_mach),
        "quasi_1d": quasi_1d,
    }


def print_comparison(comparison, vertical_time, natural_time):
    """Print timing and accuracy on the common vertical sections."""
    vertical_error = np.nanmax(
        np.abs(comparison["vertical_mean"] - comparison["quasi_1d"])
    )
    natural_error = np.nanmax(
        np.abs(comparison["natural_mean"] - comparison["quasi_1d"])
    )
    between_methods = np.nanmax(
        np.abs(comparison["vertical_mean"] - comparison["natural_mean"])
    )
    print("marcher           CPU time    max |mean Mach - quasi-1D|")
    print(f"VerticalFront  {vertical_time:10.3f} s  {vertical_error:24.3e}")
    print(f"CharacNet      {natural_time:10.3f} s  {natural_error:24.3e}")
    print(f"maximum mean-Mach difference between marchers: {between_methods:.3e}")
    print(
        "CPU-time ratio VerticalFront/CharacNet: "
        f"{vertical_time / natural_time:.3f}"
    )


def plot_comparison(height, bottom, top, vertical, natural, comparison):
    """Plot both meshes, their section averages, and their Mach difference."""
    figure, axes = plt.subplots(
        2, 2, figsize=(14, 9), constrained_layout=True
    )
    mach_min = min(np.nanmin(vertical.mach), np.nanmin(natural.mach))
    mach_max = max(np.nanmax(vertical.mach), np.nanmax(natural.mach))
    levels = np.linspace(mach_min, mach_max, 24)
    wall_x = np.linspace(0.0, LENGTH, 401)

    for ax, result, title in (
        (axes[0, 0], vertical, "VerticalFront"),
        (axes[0, 1], natural, "CharacNet"),
    ):
        x_grid = result.x_grid
        valid = np.isfinite(x_grid) & np.isfinite(result.y)
        field = ax.tricontourf(
            x_grid[valid], result.y[valid], result.mach[valid],
            levels=levels, cmap="viridis",
        )
        plot_characteristic_mesh(
            ax, result, station_skip=40, point_skip=8,
            linewidth=0.45, alpha=0.55,
        )
        ax.plot(wall_x, bottom.ordinate(wall_x), "k-", linewidth=1.5)
        ax.plot(wall_x, top.ordinate(wall_x), "k-", linewidth=1.5)
        ax.set(xlim=(0.0, LENGTH), xlabel="x", ylabel="y", title=title)
        ax.set_aspect("equal", adjustable="box")
    figure.colorbar(field, ax=axes[0], label="Mach number", shrink=0.9)

    axes[1, 0].plot(
        comparison["x"], comparison["vertical_mean"],
        label="VerticalFront",
    )
    axes[1, 0].plot(
        comparison["x"], comparison["natural_mean"], label="CharacNet"
    )
    axes[1, 0].plot(
        comparison["x"], comparison["quasi_1d"], "k--", label="quasi-1D"
    )
    axes[1, 0].set(
        xlabel="x", ylabel="section-mean Mach", title="Common vertical cuts"
    )
    axes[1, 0].grid(alpha=0.25)
    axes[1, 0].legend()

    difference = np.abs(
        comparison["vertical_mach"] - comparison["natural_mach"]
    )
    error = axes[1, 1].contourf(
        comparison["x_grid"], comparison["y"], difference,
        levels=20, cmap="magma",
    )
    axes[1, 1].plot(wall_x, -0.5 * height(wall_x), "k-", linewidth=1.5)
    axes[1, 1].plot(wall_x, 0.5 * height(wall_x), "k-", linewidth=1.5)
    axes[1, 1].set(
        xlabel="x", ylabel="y", title="|Mach(VerticalFront) - Mach(CharacNet)|"
    )
    axes[1, 1].set_aspect("equal", adjustable="box")
    figure.colorbar(error, ax=axes[1, 1], label="Mach difference")
    return figure


if __name__ == "__main__":
    results = solve_comparison()
    height, bottom, top, vertical, natural, vertical_time, natural_time = results
    comparison = compare_on_vertical_sections(height, vertical, natural)
    print_comparison(comparison, vertical_time, natural_time)
    figure = plot_comparison(
        height, bottom, top, vertical, natural, comparison
    )
    figure.savefig(
        Path(__file__).with_name("case-marching-comparison.png"), dpi=160
    )
    plt.show()
