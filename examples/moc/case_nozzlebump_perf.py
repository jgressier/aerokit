"""Convergence and iteration counts for a top-wall bump in planar/axi MOC.

Run ``python examples/moc/convperf_bump.py``. A half-cosine transition
connects HEIGHT to OUTLET_HEIGHT. A shorter cosine bump with peak
height AMPLITUDE is superimposed; its compact support ensures it does not
change either end height. The wall is extended tangentially past the exit
because the natural net reaches a front beyond the requested exit plane.
The lower wall is the planar symmetry
line or the axis of revolution. Each method
uses the same inlet and geometry; CharacNet's fronts extend just beyond the
requested exit and are interpolated back to that plane.

The convergence study compares section-averaged exit Mach and mass-flow
imbalance for four inlet grids. Midpoint integration on a common physical
exit plane uses planar per-unit-span or axisymmetric 2*pi*r weights. Iteration
statistics count outer node iterations only, excluding inlet, unused nodes,
and non-iterative VerticalFront boundaries (reported separately). They do not
include the Prandtl--Meyer inversion. Marchers have different nodes and local
equations, so iteration averages are not equivalent measures of computational
work. Timings include the solve and crossing checks, not interpolation/plots;
normalization uses completed fronts times points per front, including inlet
and CharacNet's unused staggered slots.
"""

import argparse
from pathlib import Path
import sys
from time import perf_counter

import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from matplotlib.transforms import IdentityTransform
import numpy as np

repository_root = Path(__file__).resolve().parents[2]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import degree as deg
from aerokit.aero import MassFlow
from aerokit.aero.model2D import State2DMach
from aerokit.moc import CharacNet, MOC2D, MOC2DAxi, VerticalFront, Wall, interpolate_mesh


LENGTH = 2
HEIGHT = 1.0
OUTLET_HEIGHT = 1.5
AMPLITUDE = 0.025
BUMP_CENTER = 0.3  # position as a fraction of LENGTH
BUMP_WAVELENGTH = 0.5  # full cosine wavelength as a fraction of LENGTH
INLET_MACH = 1.6
MAX_ITERATIONS = 100


class OrderSector(Wedge):
    """Circular sector in display space, aligned with a local order slope."""

    def __init__(self, ax, n0, n1, anchor, order, **kwargs):
        super().__init__((0, 0), 1, 0, 1, transform=IdentityTransform(), **kwargs)
        self.reference_axes = ax
        self.n0, self.n1, self.anchor, self.order = n0, n1, anchor, order
        self.set_in_layout(False)

    def draw(self, renderer):
        n_next = self.n0 * 1.001
        y_next = self.anchor * ((self.n0-1)/(n_next-1))**self.order
        origin, tip = self.reference_axes.transData.transform(
            [(self.n0, self.anchor), (n_next, y_next)]
        )
        direction = tip - origin
        self.set_center(origin)
        y_end = self.anchor * ((self.n0-1)/(self.n1-1))**self.order
        slope_end = self.reference_axes.transData.transform((self.n1, y_end))
        self.set_radius(np.linalg.norm(slope_end - origin))
        self.set_theta1(np.degrees(np.arctan2(direction[1], direction[0])))
        self.set_theta2(0)
        super().draw(renderer)


def top_wall():
    """Half-cosine expansion plus a compact shorter-wavelength bump."""
    def ordinate(x):
        t = np.asarray(x, dtype=float) / LENGTH
        inner = np.clip(t, 0.0, 1.0)
        z = (t-BUMP_CENTER) / BUMP_WAVELENGTH
        bump = np.where(np.abs(z) <= 0.5, 0.5*AMPLITUDE*(1+np.cos(2*np.pi*z)), 0.0)
        return HEIGHT + 0.5*(OUTLET_HEIGHT-HEIGHT)*(1.0-np.cos(np.pi*inner)) + bump

    def angle(x):
        t = np.asarray(x, dtype=float) / LENGTH
        z = (t-BUMP_CENTER) / BUMP_WAVELENGTH
        slope = (OUTLET_HEIGHT-HEIGHT)*np.pi/(2*LENGTH)*np.sin(np.pi*np.clip(t, 0.0, 1.0))
        slope += np.where(np.abs(z) <= 0.5,
                          -AMPLITUDE*np.pi/(BUMP_WAVELENGTH*LENGTH)*np.sin(2*np.pi*z), 0.0)
        return deg.atan(slope)

    return Wall(ordinate, angle, name="half-cosine wall with cosine bump")


def case_color(geometry, method):
    """Darker colours denote VerticalFront; lighter colours denote CharacNet."""
    return {("planar", "VerticalFront"): "#08519c",
            ("planar", "CharacNet"): "#6baed6",
            ("axisymmetric", "VerticalFront"): "#b44b00",
            ("axisymmetric", "CharacNet"): "#fdae6b"}[(geometry, method)]


def solve_case(geometry, method, npoint):
    """Solve one case; CharacNet uses four more inlet points than requested."""
    wall = top_wall()
    if method == "CharacNet":
        npoint += 4
    inlet_y = np.linspace(0, float(wall.ordinate(0)), npoint)
    if method == "VerticalFront":
        marcher = VerticalFront()
        stations = np.linspace(0, LENGTH, 3*(npoint-1) + 1)
    elif method == "CharacNet":
        marcher = CharacNet(x_stop=LENGTH)
        stations = 8*npoint  # maximum number of fronts
    else:
        raise ValueError("unknown marcher")
    if geometry == "planar":
        solver = MOC2D(Wall.axis(), wall, marcher=marcher, intersection_policy="record",
                       max_iterations=MAX_ITERATIONS)
    elif geometry == "axisymmetric":
        solver = MOC2DAxi(wall, marcher=marcher, intersection_policy="record",
                          max_iterations=MAX_ITERATIONS)
    else:
        raise ValueError("unknown geometry")
    start = perf_counter()
    result = solver.solve(stations, inlet_y, State2DMach(Mach=INLET_MACH))
    return result, perf_counter() - start


def exit_metrics(result, geometry, nquad=1000):
    """Common-plane exit profile, area mean Mach and inlet/exit mass error."""
    radius = float(top_wall().ordinate(LENGTH))
    eta = (np.arange(nquad) + 0.5) / nquad
    y = eta*radius
    fields = interpolate_mesh(result, LENGTH, y, fields=("mach", "angle", "rho", "p"))
    if not all(np.all(np.isfinite(value)) for value in fields.values()):
        raise RuntimeError("common exit plane lies outside the computed mesh")
    state = State2DMach(fields["mach"], fields["angle"], fields["rho"], fields["p"],
                        gamma=result.gamma).to_components()
    if geometry == "planar":
        weights = np.full(nquad, radius/nquad)
        inlet_area = float(top_wall().ordinate(0))
    else:
        weights = 2*np.pi*y*radius/nquad
        inlet_area = np.pi*float(top_wall().ordinate(0))**2
    mean_mach = np.sum(fields["mach"]*weights)/np.sum(weights)
    mass_exit = np.sum(state.rho*state.u*weights)
    inlet = State2DMach(Mach=INLET_MACH, gamma=result.gamma).to_components()
    mass_in = inlet.rho*inlet.u*inlet_area
    return eta, fields["mach"], mean_mach, mass_exit/mass_in - 1.0


def plot_results(results, levels):
    """Plot the finest fields and all convergence/iteration diagnostics."""
    keys = [(g, m) for g in ("planar", "axisymmetric")
            for m in ("VerticalFront", "CharacNet")]
    # Show each available case on its finest successful grid and identify it;
    # a failed marcher should not hide the successfully computed fields.
    finest = {key: max(n for n in levels if (*key, n) in results)
              for key in keys if any((*key, n) in results for n in levels)}
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    plot_fields(fig, axes, results, finest)

    fig2, panels = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    for geometry, method in keys:
        ns = [n for n in levels if (geometry, method, n) in results]
        if not ns:
            continue
        rows = [results[(geometry, method, n)] for n in ns]
        actual_ns = np.array(ns) + (4 if method == "CharacNet" else 0)
        label = f"{geometry} / {method}"
        color = case_color(geometry, method)
        style = "-" if method == "VerticalFront" else "--"
        mean = np.array([r[2][2] for r in rows])
        mass_error = np.abs(np.array([100*r[2][3] for r in rows]))
        panels[0, 0].semilogx(actual_ns, mean, marker="o", ls=style, color=color, label=label)
        # The finest available solution is a reference, not an exact solution;
        # omit its identically zero difference on a logarithmic axis.
        if len(ns) > 1:
            error = np.abs(mean[:-1] - mean[-1])
            panels[0, 1].loglog(actual_ns[:-1], np.where(error > 0, error, np.nan),
                                 marker="o", ls=style, color=color, label=label)
        panels[0, 2].loglog(actual_ns, np.where(mass_error > 0, mass_error, np.nan),
                            marker="o", ls=style, color=color, label=label)
        stats = [r[0].iteration_statistics() for r in rows]
        avg = np.array([s["mean"] for s in stats])
        bounds = np.array([[s["min"] for s in stats], [s["max"] for s in stats]])
        panels[1, 0].errorbar(actual_ns, avg, yerr=np.vstack((avg-bounds[0], bounds[1]-avg)),
                              fmt="none", color=color, elinewidth=7, capsize=5,
                              capthick=2, alpha=0.3)
        panels[1, 0].plot(actual_ns, avg, marker="o", ls=style, color=color, label=label)
        panels[1, 1].loglog(actual_ns, [r[1]/r[0].mach.size for r in rows], marker="o",
                            ls=style, color=color, label=label)
    panels[0, 0].set(title="Exit section-average Mach", ylabel="area-weighted mean Mach")
    panels[0, 1].set(title="Self-convergence of mean Mach", ylabel="|M - M on finest available grid|")
    panels[0, 2].set(title="Mass conservation", ylabel="|exit / inlet - 1| [%]")
    panels[1, 0].set_xscale("log")
    max_iterations = max(r[0].iteration_statistics()["max"] for r in results.values())
    if max_iterations > 20:
        panels[1, 0].set_yscale("log")
    panels[1, 0].set(title="Outer iterations per iterative node", ylabel="mean; bars: min to max")
    panels[1, 1].set(title="Normalized wall-clock solve time", ylabel="seconds / (fronts × points)")
    panels[1, 2].set_visible(False)
    for ax in (panels[0, 1], panels[0, 2]):
        # Reference sectors use h proportional to 1/(N-1), not N itself.
        # Their vertical offset is arbitrary; they are guides, not fits.
        data = np.concatenate([np.asarray(line.get_ydata(), dtype=float)
                               for line in ax.lines]) if ax.lines else np.array([])
        positive = data[np.isfinite(data) & (data > 0)]
        if positive.size:
            n0 = float(levels[0])
            n1 = min(float(levels[-1]), 1.6*n0)
            anchor = float(np.median(positive))
            n_ref = np.linspace(n0, n1, 100)
            for order, opacity in ((2, 0.10), (1, 0.16)):
                ax.add_artist(OrderSector(ax, n0, n1, anchor, order, facecolor="0.4",
                                          edgecolor="0.4", linewidth=0.6,
                                          alpha=opacity, zorder=2))
            for order, linestyle in ((1, ":"), (2, "-.")):
                ax.plot(n_ref, anchor*((n0-1)/(n_ref-1))**order,
                        color="0.35", ls=linestyle, lw=1.4,
                        label=rf"$O(h^{order})$ reference")
    for ax in panels.flat[:5]:
        ax.set_xlabel("inlet points")
        ax.grid(alpha=0.25, which="both")
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize="small")
    return fig, fig2


def plot_fields(fig, axes, results, finest):
    """Plot each case at its finest successful resolution, marking failures."""
    all_mach = [results[(g, m, n)][0].mach for (g, m), n in finest.items()]
    vmin = min(np.nanmin(field) for field in all_mach)
    vmax = max(np.nanmax(field) for field in all_mach)
    contours = np.linspace(vmin, vmax, 25)
    for row, geometry in enumerate(("planar", "axisymmetric")):
        for col, method in enumerate(("VerticalFront", "CharacNet")):
            ax = axes[row, col]
            key = (geometry, method)
            if key not in finest:
                ax.text(0.5, 0.5, "No completed solution", ha="center", va="center",
                        transform=ax.transAxes)
                ax.set(title=f"{geometry}: {method}", xlabel="x", ylabel="y or r")
                continue
            npoint = finest[key]
            result, _, (eta, mach, _, _) = results[(geometry, method, npoint)]
            if result.x.ndim == 1:
                field = ax.contourf(result.x_grid, result.y, result.mach,
                                    levels=contours, cmap="inferno")
            else:
                valid = np.isfinite(result.x_grid) & np.isfinite(result.mach)
                field = ax.tricontourf(result.x_grid[valid], result.y[valid],
                                       result.mach[valid], levels=contours, cmap="inferno")
            xx = np.linspace(0, LENGTH, 401)
            ax.plot(xx, top_wall().ordinate(xx), "k-", lw=1.5)
            ax.axhline(0, color="black", lw=1)
            actual_points = npoint + (4 if method == "CharacNet" else 0)
            ax.set(title=f"{geometry}: {method} (N={actual_points})", xlabel="x", ylabel="y or r",
                   xlim=(0, LENGTH), ylim=(0, max(HEIGHT, OUTLET_HEIGHT)+abs(AMPLITUDE)+0.03))
            ax.set_aspect("equal", adjustable="box")
            fig.colorbar(field, ax=ax, label="Mach")
            axes[row, 2].plot(mach, eta, color=case_color(geometry, method),
                              label=f"{method} (N={actual_points})")
        # A quasi-1D isentropic reference assumes a uniform axial exit flow.
        gamma = next(iter(results.values()))[0].gamma
        radius_ratio = float(top_wall().ordinate(LENGTH) / top_wall().ordinate(0))
        area_ratio = radius_ratio**(1 if geometry == "planar" else 2)
        reference_mach = float(MassFlow.MachSup_Sigma(
            MassFlow.Sigma_Mach(INLET_MACH, gamma)*area_ratio, gamma))
        axes[row, 2].axvline(reference_mach, color="0.2", ls="--",
                             label=f"Quasi-1D: M={reference_mach:.3f}")
        axes[row, 2].set(title=f"{geometry}: exit profile", xlabel="Mach", ylabel="y/R or r/R")
        axes[row, 2].grid(alpha=0.25)
        if axes[row, 2].get_legend_handles_labels()[0]:
            axes[row, 2].legend()

def main():
    global LENGTH, AMPLITUDE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", nargs="+", type=int, default=[11, 21, 41, 81],
                        help="increasing inlet resolutions (default: 11 21 41 81 161)")
    parser.add_argument("--length", type=float, default=LENGTH)
    parser.add_argument("--amplitude", type=float, default=AMPLITUDE)
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    if not (np.isfinite(args.length) and np.isfinite(args.amplitude)
            and args.length > 0 and args.amplitude >= 0):
        parser.error("length must be positive and amplitude must be nonnegative")
    LENGTH, AMPLITUDE = args.length, args.amplitude
    if len(args.points) < 2 or any(n < 3 for n in args.points) or any(
        b <= a for a, b in zip(args.points, args.points[1:])
    ):
        parser.error("--points requires at least two strictly increasing integers >= 3")
    results = {}
    print("Statistics exclude inlet/unused nodes and direct boundary evaluations; "
          "they exclude the Prandtl-Meyer inverse iterations.")
    for npoint in args.points:
        for geometry in ("planar", "axisymmetric"):
            for method in ("VerticalFront", "CharacNet"):
                try:
                    result, elapsed = solve_case(geometry, method, npoint)
                    metrics = exit_metrics(result, geometry)
                except (ValueError, RuntimeError) as error:
                    actual_points = npoint + (4 if method == "CharacNet" else 0)
                    print(f"N={npoint:3d} {geometry:12s} {method:13s} "
                          f"(inlet points={actual_points}): FAILED: {error}", flush=True)
                    continue
                results[(geometry, method, npoint)] = (result, elapsed, metrics)
                stats = result.iteration_statistics()
                actual_points = npoint + (4 if method == "CharacNet" else 0)
                print(f"N={npoint:3d} {geometry:12s} {method:13s} (inlet points={actual_points}): "
                      f"mean M={metrics[2]:.8f}, mass error={metrics[3]:+.4%}, "
                      f"iterations min/mean/max={stats['min']}/{stats['mean']:.2f}/{stats['max']}, "
                      f"iterative={stats['count']}, direct={stats['direct']}, "
                      f"crossings={len(result.crossings)}, solve={elapsed:.2f}s, "
                      f"time/(fronts*points)={elapsed/result.mach.size:.3e}s "
                      f"({result.mach.shape[0]} fronts × {result.mach.shape[1]} points)", flush=True)
    if not results:
        raise SystemExit("No case completed; adjust the bump geometry or marching resolution.")
    figures = plot_results(results, args.points)
    if args.no_show:
        for fig in figures:
            if fig is not None:
                plt.close(fig)
    else:
        plt.show()


if __name__ == "__main__":
    main()
