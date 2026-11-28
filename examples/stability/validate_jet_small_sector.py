"""Small-sector m=0 jet validation with radial grid refinement.

Run: python -m examples.stability.validate_jet_small_sector --degrees 30
NSaxi includes the axis; NScyl has rmin>0 and different inner conditions.
The Fourier block is an exact restriction of the axisymmetric 2D operator,
not an independent 2D calculation. Candidate tracking uses frequency proximity.
"""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from examples.stability.jet_validation_common import convergence, plot_grid_comparison, plot_mesh_spacing, plot_mode_pair


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--degrees', type=float, choices=(10., 30.), default=30.)
    p.add_argument('--levels', type=int, nargs='+', default=[32, 48, 64])
    p.add_argument('--ntheta', type=int, default=6)
    p.add_argument('--rmin', type=float, default=0.02)
    p.add_argument('--rmax', type=float, default=10.)
    p.add_argument('--mach', type=float, default=0.8)
    p.add_argument('--thickness', type=float, default=0.2)
    p.add_argument('--kx', type=float, default=1.)
    p.add_argument('--cluster-strength', type=float, default=2.)
    p.add_argument('--cluster-width', type=float, default=0.5)
    p.add_argument('--save', help='save convergence figure')
    p.add_argument('--no-plot', action='store_true')
    a = p.parse_args()
    sets = {}
    for name, strength in (('regular', 0.), ('clustered', a.cluster_strength)):
        print('\n{} compact radial grid:'.format(name), flush=True)
        sets[name] = convergence(a.levels, [0], a.ntheta, a.degrees, rmin=a.rmin, rmax=a.rmax,
                                 mach=a.mach, thickness=a.thickness, kx=a.kx,
                                 strength=strength, width=a.cluster_width)
    print('Different axis/inner boundaries; candidate proximity is not a convergence proof.')
    if not a.no_plot:
        fig = plot_grid_comparison(sets)
        try:
            mesh_fig = plot_mesh_spacing(sets)
        except ValueError as exc:
            print('Mesh plot unavailable: {}'.format(exc))
            mesh_fig = None
        if a.save:
            fig.savefig(a.save, dpi=160)
            print('Saved {}'.format(a.save))
            if mesh_fig is not None:
                path = Path(a.save)
                mesh_path = path.with_name(path.stem + '-mesh' + path.suffix)
                mesh_fig.savefig(mesh_path, dpi=160)
                print('Saved {}'.format(mesh_path))
            for name, results in sets.items():
                if results[0]:
                    path = Path(a.save)
                    mode_path = path.with_name(path.stem + '-' + name + '-mode' + path.suffix)
                    plot_mode_pair(results[0][-1]).savefig(mode_path, dpi=160)
                    print('Saved {}'.format(mode_path))
        else:
            for results in sets.values():
                if results[0]:
                    plot_mode_pair(results[0][-1])
            plt.show()


if __name__ == '__main__':
    main()
