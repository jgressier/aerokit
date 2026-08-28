"""Smooth Gaussian bump in the planar simple-wave regime.

The geometry is based on ``notebooks/aero/Caract-02-smooth wall.ipynb``.  Its
amplitude is reduced from 0.1 to 0.05 so the first theoretical C+ intersection
lies downstream of the plotted domain.  A high solid top-wall solution is
compared with a compact nonreflecting-boundary solution and simple-wave theory.
"""

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[3]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import Supersonic as sup
from aerokit.aero import degree as deg
from aerokit.aero.MOC import (
    MOC2D, NonReflectingBoundary, Wall, interpolate_line,
)
from aerokit.aero.model2D import State2DMach
from aerokit.aero.simplewave import PlanarSimpleWave
from _plot import plot_mach_field, plot_mesh


MACH0 = 2.0
AMPLITUDE = 0.1
WIDTH = 0.5
X_MIN = -1.
X_MAX = 1.
HIGH_TOP_Y = 1.5 # far field with a "far" wall
SOFT_TOP_Y = 0.5 # soft wall (non reflecting BC)
CUT_X = 0.


def bump_wall():
    def ordinate(x):
        x = np.asarray(x)
        return AMPLITUDE * np.exp(-(x / WIDTH) ** 2)

    def angle(x):
        x = np.asarray(x)
        slope = ordinate(x) * (-2.0 * x / WIDTH**2)
        return deg.atan(slope)

    return Wall(ordinate, angle, name="Gaussian bump")


def solve_bump(top, npoint, nstation=221, animate=False):
    """Compute the bump flow, optionally displaying the MOC front march.

    Parameters
    ----------
    top : Wall or NonReflectingBoundary
        Upper boundary of the computational domain.
    npoint, nstation : int
        Numbers of transverse points and axial marching stations.
    animate : bool or callable, optional
        Passed to :meth:`MOC2D.solve`.  True displays computed points and the
        actual C+/C- segments; a callable receives each completed front.
    """
    x = np.linspace(X_MIN, X_MAX, nstation)
    wall = bump_wall()
    result = MOC2D(wall, top).solve(
        x,
        np.linspace(float(wall.ordinate(X_MIN)), float(top.ordinate(X_MIN)), npoint),
        State2DMach(Mach=MACH0),
        animate=animate,
    )
    return result


def theoretical_solution():
    wall = bump_wall()
    return PlanarSimpleWave(
        wall, np.linspace(X_MIN, X_MAX, 6001), State2DMach(Mach=MACH0)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--animate", action="store_true",
        help="animate the compact bump solution as its MOC fronts are computed",
    )
    arguments = parser.parse_args()

    invariant = sup.PrandtlMeyer_Mach(MACH0)
    high = solve_bump(Wall.line(HIGH_TOP_Y, name="high top wall"), 161)
    compact = solve_bump(
        NonReflectingBoundary.line(SOFT_TOP_Y, invariant), 81, nstation=441,
        animate=arguments.animate,
    )
    theory = theoretical_solution()
    cut_bottom = float(bump_wall().ordinate(CUT_X))
    high_cut = interpolate_line(
        high, (CUT_X, cut_bottom), (CUT_X, SOFT_TOP_Y),
        npoint=401, fields=("mach", "angle"),
    )
    compact_cut = interpolate_line(
        compact, (CUT_X, cut_bottom), (CUT_X, SOFT_TOP_Y),
        npoint=401, fields=("mach", "angle"),
    )
    theoretical_cut = theory.vertical_profile(CUT_X, compact_cut["y"])
    print("Common C- invariant theta+omega:", theory.cminus_invariant)
    print("First theoretical C+ intersection x:", theory.first_intersection_x())
    print(
        "Compact-boundary maximum Mach error:",
        np.max(np.abs(compact_cut["mach"] - theoretical_cut["mach"])),
    )

    figure, axes = plt.subplots(2, 2, figsize=(14, 10))
    plot_mach_field(axes[0, 0], compact, "Gaussian bump: compact simple-wave domain")
    plot_mesh(axes[0, 1], compact, point_skip=5)

    axes[1, 0].plot(high_cut["mach"], high_cut["y"], label="high top wall")
    axes[1, 0].plot(compact_cut["mach"], compact_cut["y"], label="nonreflecting top")
    axes[1, 0].plot(
        theoretical_cut["mach"], compact_cut["y"], "k--", linewidth=2.0,
        label="theoretical simple wave",
    )
    axes[1, 0].set(
        title=rf"Vertical comparison at $x={CUT_X:g}$",
        xlabel="Mach number", ylabel="y",
    )
    axes[1, 0].grid(alpha=0.3)
    axes[1, 0].legend()

    ray_indices = np.arange(0, len(theory.wall_x), 150)
    intersection_x = theory.first_intersection_x()
    ray_end_x = min(1.0, intersection_x + 0.08)
    for index in ray_indices:
        x0 = theory.wall_x[index]
        y0 = theory.wall_y[index]
        x1 = ray_end_x
        y1 = y0 + theory.cplus_slope[index] * (x1 - x0)
        axes[1, 1].plot((x0, x1), (y0, y1), color="tab:red", linewidth=0.7)
    wall_x = np.linspace(X_MIN, X_MAX, 501)
    axes[1, 1].plot(wall_x, bump_wall().ordinate(wall_x), "k-", linewidth=2.0)
    axes[1, 1].axvline(
        intersection_x, color="tab:orange", linestyle="--",
        label="first adjacent-ray intersection",
    )
    axes[1, 1].set(
        title="Theoretical straight C+ rays", xlabel="x", ylabel="y",
        xlim=(X_MIN, ray_end_x), ylim=(-0.02, 0.65),
    )
    axes[1, 1].grid(alpha=0.2)
    axes[1, 1].legend()
    figure.tight_layout()
    figure.savefig(Path(__file__).with_name("case-bump.png"), dpi=160)
    plt.show()
