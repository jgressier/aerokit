"""Full sector spectrum of an axisymmetric jet, compared with NSaxi.

The base state is axisymmetric. Every discrete angular Fourier block of the
NScyl operator is solved, including negative modes and the Nyquist block; this
is the complete finite spectrum of the discrete 2D problem, not a shift search.
This separation is not applicable to an angularly varying base state.

Run: python -m examples.stability.compare_nsaxi_nscyl --save-prefix /tmp/jet
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
import scipy.linalg as la
from aerokit.stability.NS import NSaxi
from examples.stability.jet_validation_common import state, select_kh, fourier_block, setup_cyl, convergence, plot_convergence


def compute_comparison(nr=64, nr_axi=81, ntheta=30, degrees=180,
                       rmin=0.02, rmax=10.0, mach=0.8, thickness=0.2,
                       kx=1.0, ux_inner_bc='neumann', strength=2., width=0.5):
    factor = 360.0/degrees
    if not np.isfinite(factor) or not np.isclose(factor, round(factor)) or factor < 1:
        raise ValueError('degrees must be a positive divisor of 360')
    step = int(round(factor))
    params = dict(mach=mach, thickness=thickness, kx=kx)
    two = setup_cyl(nr, ntheta, degrees, rmin, rmax, mach, thickness, kx,
                    strength, width, ux_inner_bc)
    two.compute_operators()
    spectra, models, vectors = {}, {}, {}
    for m in (0, step, 2*step):
        one = NSaxi(nr_axi, rmin=0, rmax=rmax)
        one.set_basestate(state(one.r, m, **params))
        spectra[m], vectors[m] = one.solve_eig(finite_only=True)
        models[m] = one

    # For this real, non-swirling axisymmetric base, reflection theta -> -theta
    # maps +/- harmonics isospectrally (with u_theta changing sign). Compute
    # nonnegative blocks and include both signs in the full spectrum.
    all_values, mode0_values, mode0_vectors, mode0_transform = [], None, None, None
    for harmonic in range(ntheta//2 + 1):
        A, M, transform = fourier_block(two, harmonic)
        values, eigenvectors = la.eig(A, M)
        finite = np.isfinite(values)
        values, eigenvectors = values[finite], eigenvectors[:, finite]
        all_values.append(values)
        if harmonic and not (ntheta % 2 == 0 and harmonic == ntheta//2):
            all_values.append(values.copy())
        if harmonic == 0:
            mode0_values, mode0_vectors, mode0_transform = values, eigenvectors, transform
        print('NScyl angular block {}/{}: {} finite eigenvalues'.format(
            harmonic, ntheta//2, len(values)), flush=True)

    kh = None
    index = select_kh(spectra[0], kx)
    if index is not None and mode0_values.size:
        omega1 = spectra[0][index]
        index2 = np.argmin(abs(mode0_values - omega1))
        omega2 = mode0_values[index2]
        if omega2.imag > 0:
            kh = dict(omega1=omega1, omega2=omega2, q1=vectors[0][:, index],
                      q2=mode0_transform @ mode0_vectors[:, index2], r1=models[0].r,
                      rho1=models[0]._basestate['rho'],
                      temperature1=models[0]._basestate['P']/models[0]._basestate['rho'])
            print('m=0 KH candidates: NSaxi {}, NScyl {}; |Δω|={:.3e}'.format(
                omega1, omega2, abs(omega2-omega1)))
    if kh is None:
        print('No growing m=0 KH candidate matched; change parameters or refine.')
    return two, spectra, np.concatenate(all_values), kh


def plot_results(operator, spectra, values, kh):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    for ax in axes:
        ax.scatter(values.real, values.imag, s=70, color='black', alpha=0.1, label='NScyl full spectrum')
        for m, spectrum in spectra.items():
            ax.scatter(spectrum.real, spectrum.imag, marker='x', s=60, alpha=0.9, label='NSaxi m={}'.format(m))
        if kh is not None:
            for key, marker, color, label in (('omega1', 'o', 'gold', 'NSaxi KH candidate'),
                                      ('omega2', '*', 'magenta', 'NScyl KH candidate')):
                omega = kh[key]
                ax.scatter([omega.real], [omega.imag], s=250, marker=marker, c=color,
                           edgecolors='black', alpha=0.2, label=label, zorder=5)
        ax.axhline(0, color='0.7', lw=0.7)
        ax.set(xlabel=r'$\Re(\omega)$', ylabel=r'$\Im(\omega)$')
    axes[0].set_title('Full finite spectra')
    axes[0].legend(fontsize='small')
    axes[1].set_title('Jet-frequency region')
    axes[1].set_xlim(-0.1, operator._basestate['kx']*1.1)
    axes[1].set_ylim(-0.3, 0.5)

    base_fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    ax.plot(operator.r, operator._basestate['Ux'][:, 0])
    ax.axvline(1, color='0.5', linestyle=':')
    ax.set(xlabel='r', ylabel=r'$U_x$', title='Axial jet base flow')
    figures = [fig, base_fig]
    if kh is not None:
        mode_fig, mode_axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
        for ax, component, label in zip(mode_axes.flat, (1, 2, 0, 'p'),
                                        (r'$u_x$', r'$u_r$', r'$\rho$', r'$p$')):
            for r, q, n, rho, T, name in (
                    (kh['r1'], kh['q1'], len(kh['r1']), kh['rho1'], kh['temperature1'], 'NSaxi'),
                    (operator.r, kh['q2'], operator.nr, operator._basestate['rho'][:, 0],
                     operator._basestate['P'][:, 0]/operator._basestate['rho'][:, 0], 'NScyl')):
                v = T*q[:n] + rho*q[4*n:5*n] if component == 'p' else q[component*n:(component+1)*n]
                scale = np.max(np.abs(v))
                ax.plot(r, np.abs(v)/scale if scale else np.abs(v), label=name)
            ax.axvline(1, color='0.5', linestyle=':')
            ax.set(xlabel='r', ylabel='normalised |{}|'.format(label), title=label)
            ax.legend()
        mode_fig.suptitle('m=0 KH candidates: NSaxi {:.5g}, NScyl {:.5g}'.format(kh['omega1'], kh['omega2']))
        figures.append(mode_fig)
    return figures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nr', type=int, default=64)
    parser.add_argument('--nr-axi', type=int, default=81)
    parser.add_argument('--ntheta', type=int, default=30)
    parser.add_argument('--degrees', type=float, default=180)
    parser.add_argument('--rmin', type=float, default=0.02)
    parser.add_argument('--rmax', type=float, default=10.0)
    parser.add_argument('--cluster-strength', type=float, default=2.0)
    parser.add_argument('--cluster-width', type=float, default=0.5)
    parser.add_argument('--mach', type=float, default=0.8)
    parser.add_argument('--thickness', type=float, default=0.2)
    parser.add_argument('--kx', type=float, default=1.0)
    parser.add_argument('--ux-inner-bc', choices=('dirichlet', 'neumann'), default='neumann')
    parser.add_argument('--save-prefix')
    parser.add_argument('--no-plot', action='store_true')
    parser.add_argument('--levels', nargs='+', type=int, default=[32, 48, 64], help='radial convergence grids')
    parser.add_argument('--no-convergence', action='store_true')
    args = parser.parse_args()
    if not np.all(np.isfinite([args.degrees, args.mach, args.thickness, args.kx])) or min(args.degrees, args.mach, args.thickness, args.kx) <= 0:
        parser.error('degrees, mach, thickness and kx must be finite and positive')
    try:
        operator, spectra, values, kh = compute_comparison(
            args.nr, args.nr_axi, args.ntheta, args.degrees, args.rmin, args.rmax,
            args.mach, args.thickness, args.kx, args.ux_inner_bc, args.cluster_strength, args.cluster_width)
    except ValueError as exc:
        parser.error(str(exc))
    print('Full NScyl finite spectrum: {} eigenvalues; NSaxi modes {}'.format(len(values), list(spectra)))
    print('KH matching uses growth and eigenvalue proximity; verify eigenfunction and grid convergence.')
    conv = None
    if not args.no_convergence:
        factor = 360/args.degrees
        if not np.isclose(factor, 2):
            print('Convergence compares admissible sector modes m=0 and m={}'.format(int(round(factor))))
        conv = convergence(args.levels, [0, int(round(factor))], args.ntheta, args.degrees,
                           rmin=args.rmin, rmax=args.rmax, mach=args.mach, thickness=args.thickness,
                           kx=args.kx, strength=args.cluster_strength, width=args.cluster_width)
    if not args.no_plot:
        figures = plot_results(operator, spectra, values, kh)
        suffixes = ['spectrum', 'base-flow'] + (['kh-radial'] if kh is not None else [])
        if conv is not None:
            figures.append(plot_convergence(conv))
            suffixes.append('convergence')
        if args.save_prefix:
            for figure, suffix in zip(figures, suffixes):
                filename = '{}-{}.png'.format(args.save_prefix, suffix)
                figure.savefig(filename, dpi=160)
                print('Saved {}'.format(filename))
                plt.close(figure)
        else:
            plt.show()


if __name__ == '__main__':
    main()
