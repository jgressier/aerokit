"""Case 3: slowly varying planar nozzle versus quasi-one-dimensional flow."""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[3]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import MassFlow
from aerokit.aero import degree as deg
from aerokit.aero.MOC import MOC2D, Wall
from aerokit.aero.model2D import State2DMach
from _plot import plot_mach_field, plot_mesh


def solve_slow_nozzle(length=4.0, expansion=0.04):
    def smooth_step(x):
        coordinate = np.clip(np.asarray(x) / length, 0.0, 1.0)
        return coordinate**2 * (3.0 - 2.0 * coordinate)

    def smooth_step_derivative(x):
        coordinate = np.clip(np.asarray(x) / length, 0.0, 1.0)
        return 6.0 * coordinate * (1.0 - coordinate) / length

    def height(x):
        return 1.0 + expansion * smooth_step(x)

    def height_derivative(x):
        return expansion * smooth_step_derivative(x)

    bottom = Wall(
        lambda x: -0.5 * height(x),
        lambda x: deg.atan(-0.5 * height_derivative(x)),
    )
    top = Wall(
        lambda x: 0.5 * height(x),
        lambda x: deg.atan(0.5 * height_derivative(x)),
    )
    x = np.linspace(0.0, length, 201)
    inlet_mach = 2.0
    result = MOC2D(bottom, top).solve(
        x, np.linspace(-0.5, 0.5, 81), State2DMach(Mach=inlet_mach)
    )
    expected = MassFlow.MachSup_Sigma(
        MassFlow.Sigma_Mach(inlet_mach) * height(x) / height(x[0])
    )
    integral = np.sum(
        0.5 * (result.mach[:, 1:] + result.mach[:, :-1])
        * np.diff(result.y, axis=1), axis=1,
    )
    average = integral / (result.y[:, -1] - result.y[:, 0])
    return result, expected, average


if __name__ == "__main__":
    solution, quasi_1d, moc_average = solve_slow_nozzle()
    print("Maximum mean-Mach error:", np.max(np.abs(moc_average - quasi_1d)))

    figure, axes = plt.subplots(1, 3, figsize=(17, 5))
    plot_mach_field(axes[0], solution, "Slowly varying nozzle")
    plot_mesh(axes[1], solution, point_skip=4)
    axes[2].plot(solution.x, moc_average, label="MOC section average")
    axes[2].plot(solution.x, quasi_1d, "k--", label="quasi-1-D")
    axes[2].set(title="Nozzle acceleration", xlabel="x", ylabel="Mach number")
    axes[2].grid(alpha=0.3)
    axes[2].legend()
    figure.tight_layout()
    figure.savefig(Path(__file__).with_name("case-nozzle.png"), dpi=160)
    plt.show()
