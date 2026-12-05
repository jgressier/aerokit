"""Compare the two MOC marchers on a smooth, crossing-free wall depression.

The lower wall starts straight, drops by ``DEPTH`` and becomes straight again;
the upper wall is straight.  The downward turn is an expansion.  With the
chosen Mach-2 inlet and extent, neither marcher reports a same-family
characteristic crossing.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[3]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import degree as deg
from aerokit.aero.model2D import State2DMach
from aerokit.moc import CharacNet, MOC2D, VerticalFront, Wall, interpolate_mesh
from aerokit.moc.plot import plot_characteristic_mesh


MACH = 2.0
DEPTH = 0.06
TOP_Y = 0.8
TURN_START = 0.5
TURN_END = 1.5
LENGTH = 2.0


def lower_wall():
    """Return a C1 lower-wall depression, straight before and after the turn."""
    length = TURN_END - TURN_START

    def ordinate(x):
        progress = np.clip((np.asarray(x) - TURN_START) / length, 0.0, 1.0)
        return -0.5 * DEPTH * (1.0 - np.cos(np.pi * progress))

    def tangent_angle(x):
        progress = (np.asarray(x) - TURN_START) / length
        slope = np.where(
            (progress > 0.0) & (progress < 1.0),
            -0.5 * DEPTH * np.pi / length * np.sin(np.pi * progress),
            0.0,
        )
        return deg.atan(slope)

    return Wall(ordinate, tangent_angle, name="smooth lower-wall depression")


def solve_both():
    """Solve the same expansion with prescribed fronts and a natural net."""
    bottom = lower_wall()
    top = Wall.line(TOP_Y, name="straight upper wall")
    inlet_y = np.linspace(float(bottom.ordinate(0.0)), TOP_Y, 31)
    inlet = State2DMach(Mach=MACH)
    vertical = MOC2D(
        bottom, top, marcher=VerticalFront(), intersection_policy="record"
    ).solve(np.linspace(0.0, LENGTH, 201), inlet_y, inlet)
    natural = MOC2D(
        bottom, top,
        marcher=CharacNet(x_stop=LENGTH),
        intersection_policy="record",
    ).solve(200, inlet_y, inlet)
    if vertical.crossings or natural.crossings:
        raise RuntimeError("this example must remain upstream of any crossing")
    return bottom, top, vertical, natural


def main():
    bottom, top, vertical, natural = solve_both()
    x = np.linspace(0.0, LENGTH, 401)
    section_x = 1.0
    y = np.linspace(float(bottom.ordinate(section_x)), TOP_Y, 101)
    natural_mach = interpolate_mesh(natural, section_x, y, fields=("mach",))["mach"]
    vertical_mach = interpolate_mesh(vertical, section_x, y, fields=("mach",))["mach"]
    maximum_difference = np.nanmax(np.abs(vertical_mach - natural_mach))
    print(f"Mach inlet: {MACH:g}")
    print("Characteristic crossings: none (both marchers)")
    print(f"Maximum Mach difference at x={section_x:g}: {maximum_difference:.3e}")

    figure, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    axes[0].plot(vertical_mach, y, label="VerticalFront")
    axes[0].plot(natural_mach, y, "--", label="CharacNet")
    axes[0].set(title=rf"Mach profile at $x={section_x:g}$",
                xlabel="Mach number", ylabel="y")
    axes[0].legend()
    axes[0].grid(alpha=0.25)

    plot_characteristic_mesh(axes[1], natural, station_skip=4, point_skip=2)
    axes[1].plot(x, bottom.ordinate(x), "k-", linewidth=2, label="lower wall")
    axes[1].axhline(TOP_Y, color="k", linewidth=2, label="straight upper wall")
    axes[1].set(title="Crossing-free CharacNet mesh", xlabel="x", ylabel="y")
    axes[1].legend()
    axes[1].set_aspect("equal", adjustable="box")
    figure.tight_layout()
    figure.savefig(Path(__file__).with_name("case-bump-marching.png"), dpi=160)
    plt.show()


if __name__ == "__main__":
    main()
