"""Case 1: exact uniform Mach-2 flow through a straight channel."""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[3]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero.MOC import MOC2D, Wall
from aerokit.aero.model2D import State2DMach
from _plot import plot_mach_field, plot_mesh


def solve_uniform_channel():
    x = np.linspace(0.0, 1.0, 101)
    inlet_y = np.linspace(0.0, 1.0, 81)
    inlet = State2DMach(Mach=2.0, angle=0.0)
    result = MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(x, inlet_y, inlet)
    return result


if __name__ == "__main__":
    solution = solve_uniform_channel()
    print("Maximum Mach error:", np.max(np.abs(solution.mach - 2.0)))
    print("Maximum angle error:", np.max(np.abs(solution.angle)))

    figure, axes = plt.subplots(1, 3, figsize=(17, 5))
    plot_mach_field(axes[0], solution, "Uniform Mach field")
    plot_mesh(axes[1], solution, point_skip=6, equal_aspect=True)
    axes[2].plot(solution.y[-1], solution.mach[-1], label="MOC exit")
    axes[2].axhline(2.0, color="black", linestyle="--", label="exact")
    axes[2].set(title="Exit profile", xlabel="y", ylabel="Mach number")
    axes[2].grid(alpha=0.3)
    axes[2].legend()
    figure.tight_layout()
    figure.savefig(Path(__file__).with_name("case-uniform.png"), dpi=160)
    plt.show()
