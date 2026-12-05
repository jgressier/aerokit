"""Compare planar and axisymmetric flow for the two moc.nozzle contours.

Run ``python examples/moc/case_nozzle_planar_axi.py``. Both cases use the
same wall radius R(x), inlet Mach and symmetric inlet data. The planar case is
the upper half of a symmetric channel; the axisymmetric case is a circular
nozzle. Thus the same radius ratio gives different area ratios and different
quasi-one-dimensional references: A/A0=R/R0 in plan and (R/R0)**2 in axi.

Both ``straight`` and ``concave`` profiles reproduce the wall contours from
docs/examples/moc.nozzle.ipynb. Each pair uses the identical wall profile;
the different powers of the radius in the area ratio are intentional.
MOC is inviscid and isentropic and does not model shocks. A missing detected
crossing is not proof of a smooth physical solution; check mass conservation
and repeat at finer resolution before interpreting small differences.
"""

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[2]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import MassFlow, degree as deg
from aerokit.aero.model2D import State2DMach
from aerokit.moc import MOC2D, MOC2DAxi, Wall


LENGTH = 6.0
INLET_RADIUS = 0.5
INLET_MACH = 1.2
TARGET_PLANAR_MACH = 3.0
CONNECTION = 0.05
CONCAVE_FRACTION = 0.8
RADIUS_RATIO = float(MassFlow.Sigma_Mach(TARGET_PLANAR_MACH)
                     / MassFlow.Sigma_Mach(INLET_MACH))
trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz


def wall_profile(shape, x):
    """Return the notebook's wall radius and slope for either contour."""
    t = np.clip(np.asarray(x, dtype=float) / LENGTH, 0.0, 1.0)
    if shape not in ("straight", "concave"):
        raise ValueError("shape must be 'straight' or 'concave'")
    a = CONNECTION
    u = np.minimum(t, a)
    initial = u**2 / (2*a)
    straight = np.where(t < a, initial, t - a/2) / (1 - a/2)
    curved = np.where(t < a, initial,
                      a/2 + (t-a) - (t-a)**2/(2*(1-a))) / 0.5
    straight_slope = np.where(t < a, t/a, 1.0) / (1-a/2)
    curved_slope = np.where(t < a, t/a, (1-t)/(1-a)) / 0.5
    fraction = CONCAVE_FRACTION if shape == "concave" else 0.0
    transition = (1-fraction)*straight + fraction*curved
    derivative = (1-fraction)*straight_slope + fraction*curved_slope
    return (INLET_RADIUS*(1.0 + (RADIUS_RATIO-1)*transition),
            INLET_RADIUS*(RADIUS_RATIO-1)*derivative/LENGTH)


def solve_nozzle(shape, geometry, nstation=801, npoint=41):
    """March the upper half-channel or nozzle, including crossing checks."""
    top = Wall(lambda x: wall_profile(shape, x)[0],
               lambda x: deg.atan(wall_profile(shape, x)[1]))
    if geometry == "planar":
        solver = MOC2D(Wall.axis(), top, intersection_policy="record")
    elif geometry == "axisymmetric":
        solver = MOC2DAxi(top, intersection_policy="record")
    else:
        raise ValueError("geometry must be 'planar' or 'axisymmetric'")
    station_coordinate = np.linspace(0, 1, nstation)
    x = LENGTH * (1.0 - np.cos(np.pi/2 * station_coordinate))
    return solver.solve(x,
                        np.linspace(0, INLET_RADIUS, npoint),
                        State2DMach(Mach=INLET_MACH))


def section_metrics(solution, geometry):
    """Return mean Mach, integrated mass flow and quasi-1D Mach by station."""
    y = solution.y
    weight = np.ones_like(y) if geometry == "planar" else 2*np.pi*y
    area = trapz(weight, y, axis=1)
    mean_mach = trapz(solution.mach*weight, y, axis=1) / area
    state = solution.state(slice(None)).to_components()
    massflow = trapz(state.rho*state.u*weight, y, axis=1)
    radius = y[:, -1]
    exponent = 1 if geometry == "planar" else 2
    quasi_1d = MassFlow.MachSup_Sigma(
        MassFlow.Sigma_Mach(INLET_MACH)*(radius/radius[0])**exponent
    )
    return mean_mach, massflow, quasi_1d


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stations", type=int, default=801)
    parser.add_argument("--points", type=int, default=41)
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    solutions = {}
    for shape in ("straight", "concave"):
        for geometry in ("planar", "axisymmetric"):
            solution = solve_nozzle(shape, geometry, args.stations, args.points)
            solutions[shape, geometry] = solution
            mean, massflow, reference = section_metrics(solution, geometry)
            imbalance = np.max(np.abs(massflow / massflow[0] - 1.0))
            ratio = RADIUS_RATIO**(1 if geometry == "planar" else 2)
            print(f"{shape:8s} {geometry:12s}: area ratio={ratio:.5f}; "
                  f"exit mean Mach={mean[-1]:.6f}; 1D={reference[-1]:.6f}; "
                  f"max mass imbalance={imbalance:.3%}; "
                  f"detected crossings={len(solution.crossings)}", flush=True)

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    minimum = min(np.min(s.mach) for s in solutions.values())
    maximum = max(np.max(s.mach) for s in solutions.values())
    levels = np.linspace(minimum, maximum, 31)
    for row, shape in enumerate(("straight", "concave")):
        for column, geometry in enumerate(("planar", "axisymmetric")):
            solution = solutions[shape, geometry]
            _, _, reference = section_metrics(solution, geometry)
            ax = axes[row, column]
            contour = ax.contourf(solution.x_grid, solution.y, solution.mach,
                                  levels=levels, cmap="viridis")
            ax.plot(solution.x, solution.y[:, -1], "k-")
            ax.axhline(0, color="black", linewidth=0.8)
            ax.set(title=f"{shape.capitalize()} - {geometry}", xlabel="x", ylabel="y or r")
            ax.set_aspect("equal", adjustable="box")
            fig.colorbar(contour, ax=ax, label="Mach")
            ax = axes[row, 2]
            ax.plot(solution.mach[-1], solution.y[-1]/solution.y[-1, -1], label=geometry)
            ax.axvline(reference[-1], linestyle="--", linewidth=1,
                       color="C0" if geometry == "planar" else "C1")
        axes[row, 2].set(title=f"{shape.capitalize()}: exit profiles",
                         xlabel="Mach (dashed: quasi-1D)", ylabel="y/R or r/R")
        axes[row, 2].grid(alpha=0.25)
        axes[row, 2].legend()
    if args.no_show:
        plt.close(fig)
    else:
        plt.show()


if __name__ == "__main__":
    main()
