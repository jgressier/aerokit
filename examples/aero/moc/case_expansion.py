"""Case 2: smooth expansion wall and vertical-profile convergence study."""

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


TURN = -5.0
LENGTH = 0.6
SMOOTHING_LENGTH = 0.06
CUT_X = 0.45
FAR_FIELD_Y = 0.55


def smooth_wall():
    """Return a C-infinity wall whose angle changes smoothly from 0 to TURN."""
    asymptotic_slope = deg.tan(TURN)

    def ordinate(x):
        x = np.asarray(x)
        return asymptotic_slope * (
            x - SMOOTHING_LENGTH * (1.0 - np.exp(-x / SMOOTHING_LENGTH))
        )

    def angle(x):
        x = np.asarray(x)
        return deg.atan(asymptotic_slope * (1.0 - np.exp(-x / SMOOTHING_LENGTH)))

    return Wall(ordinate, angle, name="smooth expansion wall")


def solve_expansion(nstation, npoint):
    x = np.linspace(0.0, LENGTH, nstation)
    inlet = State2DMach(Mach=2.0)
    invariant = sup.PrandtlMeyer_Mach(inlet.Mach)
    result = MOC2D(
        smooth_wall(), NonReflectingBoundary.line(FAR_FIELD_Y, invariant)
    ).solve(
        x, np.linspace(0.0, FAR_FIELD_Y, npoint), inlet
    )
    bottom_at_cut = float(smooth_wall().ordinate(CUT_X))
    cut = interpolate_line(
        result, (CUT_X, bottom_at_cut), (CUT_X, FAR_FIELD_Y),
        npoint=401, fields=("mach",),
    )
    theory = PlanarSimpleWave(
        smooth_wall(), np.linspace(0.0, LENGTH, 4001), inlet
    ).vertical_profile(CUT_X, cut["y"])
    return result, cut, theory


def convergence_study():
    """Return three solutions and errors relative to simple-wave theory."""
    resolutions = ((41, 61), (81, 121), (161, 241))
    cases = [solve_expansion(*resolution) for resolution in resolutions]
    errors = np.array([
        np.sqrt(np.nanmean((cut["mach"] - theory["mach"]) ** 2))
        for _, cut, theory in cases
    ])
    spacing = np.array([LENGTH / (resolution[0] - 1) for resolution in resolutions])
    return resolutions, cases, spacing, errors


if __name__ == "__main__":
    resolutions, cases, spacing, errors = convergence_study()
    for resolution, error in zip(resolutions, errors):
        print(f"{resolution}: vertical-profile RMS error={error:.8g}")

    finest, finest_cut, finest_theory = cases[-1]
    figure, axes = plt.subplots(2, 2, figsize=(13, 10))
    plot_mach_field(axes[0, 0], finest, "Smooth-wall expansion")
    axes[0, 0].plot(finest_cut["x"], finest_cut["y"], "w--", linewidth=1.5)
    plot_mesh(axes[0, 1], finest, point_skip=12, equal_aspect=True)

    for resolution, (_, cut, _) in zip(resolutions, cases):
        axes[1, 0].plot(cut["mach"], cut["y"], label=f"{resolution[0]} x {resolution[1]}")
    axes[1, 0].plot(
        finest_theory["mach"], finest_cut["y"], "k--", linewidth=2.0,
        label="theoretical simple wave",
    )
    axes[1, 0].set(
        title=rf"Vertical profiles at $x={CUT_X:g}$",
        xlabel="Mach number", ylabel="y",
    )
    axes[1, 0].grid(alpha=0.3)
    axes[1, 0].legend()

    axes[1, 1].loglog(spacing, errors, "o-", label="RMS profile error")
    axes[1, 1].set(
        title="Convergence to simple-wave theory",
        xlabel=r"$\Delta x$", ylabel="RMS Mach error",
    )
    axes[1, 1].grid(which="both", alpha=0.3)
    axes[1, 1].legend()
    figure.tight_layout()
    figure.savefig(Path(__file__).with_name("case-expansion.png"), dpi=160)
    plt.show()
