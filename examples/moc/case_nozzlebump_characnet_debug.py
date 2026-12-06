"""Diagnose the natural characteristic net for the convperf_bump geometry.

Examples::

    python examples/moc/characnet__debug.py --geometry axisymmetric --points 25
    python examples/moc/characnet__debug.py --iteration-policy accept --max-iterations 3

The solid segments are precisely the parent-to-child segments accepted by the
marcher, including nodes computed on an incomplete front. Dashed red segments
show the final attempted intersection if that node failed. A capped iteration
is only an approximation and does not disable geometry/physical checks.
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np

root = Path(__file__).resolve().parents[2]
if str(root) not in sys.path:
    sys.path.insert(0, str(root))

from aerokit.aero.model2D import State2DMach
from aerokit.moc import CharacNet, MOC2D, MOC2DAxi, Wall
import case_nozzlebump_perf as case


class TracedCharacNet(CharacNet):
    """Record actual node-to-parent connections, including an incomplete front."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.edges = {"C+": [], "C-": []}
        self.nodes = []
        self.completed_front = 0
        self.attempted_on_front = 0
        self.failure = None
        self.last_intersection = None

    def progress(self, station, *_):
        self.completed_front = station
        self.attempted_on_front = 0

    def _line_intersection(self, plus, plus_slope, minus, minus_slope, tolerance):
        self.last_intersection = None
        x, y = super()._line_intersection(plus, plus_slope, minus, minus_slope, tolerance)
        self.last_intersection = (x, y, plus_slope, minus_slope)
        return x, y

    def _interior_point(self, solver, plus_parent, minus_parent):
        self.attempted_on_front += 1
        self.last_intersection = None
        try:
            node = super()._interior_point(solver, plus_parent, minus_parent)
        except (ValueError, RuntimeError) as error:
            self.failure = dict(kind="interior", error=str(error), parents=[plus_parent, minus_parent],
                                candidate=self.last_intersection)
            raise
        self.edges["C+"].append((plus_parent[:2], node[:2]))
        self.edges["C-"].append((minus_parent[:2], node[:2]))
        self.nodes.append(node[:2])
        return node

    def _boundary_point(self, solver, boundary, parent, family, prescribed_invariant=None):
        self.attempted_on_front += 1
        try:
            node = super()._boundary_point(solver, boundary, parent, family, prescribed_invariant)
        except (ValueError, RuntimeError) as error:
            self.failure = dict(kind="boundary", error=str(error), parents=[parent], candidate=None)
            raise
        self.edges[family].append((parent[:2], node[:2]))
        self.nodes.append(node[:2])
        return node


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", choices=("planar", "axisymmetric"), default="axisymmetric")
    parser.add_argument("--points", type=int, default=21, help="actual number of inlet nodes")
    parser.add_argument("--fronts", type=int, help="maximum number of fronts (default: 8*points)")
    parser.add_argument("--max-iterations", type=int, default=case.MAX_ITERATIONS)
    parser.add_argument("--iteration-policy", choices=("raise", "accept"), default="raise")
    parser.add_argument("--amplitude", type=float, default=case.AMPLITUDE)
    parser.add_argument("--save", type=Path, help="save figure to this path")
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    if args.points < 3 or args.max_iterations < 1 or (args.fronts is not None and args.fronts < 2):
        parser.error("points >= 3, fronts >= 2, and max-iterations >= 1 are required")
    case.AMPLITUDE = args.amplitude
    wall = case.top_wall()
    marcher = TracedCharacNet(x_stop=case.LENGTH, iteration_policy=args.iteration_policy)
    kw = dict(marcher=marcher, intersection_policy="record", max_iterations=args.max_iterations)
    solver = (MOC2D(Wall.axis(), wall, **kw) if args.geometry == "planar"
              else MOC2DAxi(wall, **kw))
    inlet = np.linspace(0, float(wall.ordinate(0)), args.points)
    failure = None
    result = None
    try:
        result = solver.solve(args.fronts or 8*args.points, inlet,
                              State2DMach(Mach=case.INLET_MACH), animate=marcher.progress)
    except (ValueError, RuntimeError) as error:
        failure = error
    print(f"geometry={args.geometry}, inlet points={args.points}, max iterations={args.max_iterations}, "
          f"iteration policy={args.iteration_policy}")
    print(f"completed fronts={marcher.completed_front + 1}; accepted nodes={len(marcher.nodes)}; "
          f"unconverged accepted={len(marcher._unconverged)}")
    if failure:
        print(f"STOP: {type(failure).__name__}: {failure}")
    else:
        print(f"Reached exit: {case.LENGTH:g}; recorded crossings={len(result.crossings)}")
    if marcher.failure:
        info = marcher.failure
        print(f"failed {info['kind']} node: front {marcher.completed_front + 1}, "
              f"attempt {marcher.attempted_on_front} (fronts numbered from 0)")
        for family, parent in zip(("C+", "C-") if len(info['parents']) == 2 else ("parent",), info['parents']):
            print(f"  {family} parent: x={parent[0]:.10g}, y={parent[1]:.10g}, "
                  f"theta={parent[2]:.8g} deg, Mach={parent[3]:.8g}")
        if info['candidate'] is not None:
            x, y, sp, sm = info['candidate']
            print(f"  last intersection: x={x:.10g}, y={y:.10g}, slopes=({sp:.8g}, {sm:.8g})")
            print(f"  downstream distances from parents: "
                  f"{[float(x - p[0]) for p in info['parents']]}")
    if marcher._unconverged:
        print(f"  largest accepted final update: {max(p['residual'] for p in marcher._unconverged):.6g}")

    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(16, 7), constrained_layout=True)
    xx = np.linspace(0, case.LENGTH, 500)
    for panel in (ax, zoom):
        panel.plot(xx, wall.ordinate(xx), 'k-', lw=2, label="top wall")
        panel.axhline(0, color="black", lw=1)
        for family, color in (("C+", "#e67e22"), ("C-", "#1976b9")):
            panel.add_collection(LineCollection(marcher.edges[family], colors=color, linewidths=0.8,
                                                alpha=0.8, label=family + " computed"))
        if marcher.nodes:
            nodes = np.asarray(marcher.nodes)
            panel.scatter(nodes[:, 0], nodes[:, 1], s=3, c="0.2", zorder=3)
        if marcher._unconverged:
            panel.scatter([p['x'] for p in marcher._unconverged], [p['y'] for p in marcher._unconverged],
                          s=25, facecolors="none", edgecolors="magenta", label="accepted without convergence", zorder=4)
        if marcher.failure:
            parents = marcher.failure['parents']
            panel.scatter([p[0] for p in parents], [p[1] for p in parents], marker='o',
                          s=40, facecolors="none", edgecolors="red", label="parents", zorder=5)
            if marcher.failure['candidate'] is not None:
                x, y, _, _ = marcher.failure['candidate']
                for parent in parents:
                    panel.plot([parent[0], x], [parent[1], y], 'r--', lw=1.5)
                panel.scatter([x], [y], marker='x', s=80, c='red', label="failed candidate", zorder=5)
        panel.autoscale_view()
        panel.set(xlabel="x", ylabel="y or r")
        panel.set_aspect('equal', adjustable='box')
        panel.grid(alpha=0.25)
    ax.set_title(f"CharacNet: {args.geometry} — " + ("stopped" if failure else "exit reached"))
    if marcher.failure:
        points = [p[:2] for p in marcher.failure['parents']]
        if marcher.failure['candidate'] is not None:
            points.append(marcher.failure['candidate'][:2])
        points = np.asarray(points, dtype=float)
        center = 0.5 * (points.min(axis=0) + points.max(axis=0))
        half_width = max(0.06, 1.5 * np.max(np.ptp(points, axis=0)))
        zoom.set(xlim=(center[0]-half_width, center[0]+half_width),
                 ylim=(center[1]-half_width, center[1]+half_width), title="Failure detail")
    else:
        zoom.set_title("No local failure to zoom")
    ax.legend()
    if args.save:
        fig.savefig(args.save, dpi=160)
        print(f"Saved {args.save}")
    if not args.no_show:
        plt.show()
    else:
        plt.close(fig)


if __name__ == "__main__":
    main()
