"""Global 2D jet eigenvalues compared with NSaxi.

By default global NScyl eigenvalues near the first three sector modes' KH candidates are computed.
The optional --fourier-spectrum computes the full finite spectrum by Fourier
blocks; this diagnostic requires the axisymmetric, non-swirling base flow.

Run from the repository root to display plots after the calculations:
    python -m examples.stability.NScyl.compare_nsaxi_nscyl
Use --convergence to run the radial grid study, --save-prefix /tmp/jet to
save the figures, or --no-plot to skip them.
"""
import argparse
from pathlib import Path
import sys

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import matplotlib.pyplot as plt
import numpy as np
import scipy.linalg as la
from aerokit.stability.NS import NSaxi
from examples.stability.NScyl.jet_validation_common import state, fourier_block, setup_cyl, kh_pair, convergence, plot_convergence


def compute_comparison(nr=64, nr_axi=81, ntheta=30, degrees=180,
                       rmin=0.02, rmax=10.0, mach=0.8, thickness=0.2,
                       kx=1.0, ux_inner_bc='neumann', strength=2., width=0.5,
                       nev=4, fourier_spectrum=False, m=0, reference_spectra=None):
    factor = 360.0/degrees
    if not np.isfinite(factor) or not np.isclose(factor, round(factor)) or factor < 1:
        raise ValueError('degrees must be a positive divisor of 360')
    step = int(round(factor))
    params = dict(mach=mach, thickness=thickness, kx=kx)
    spectra = {} if reference_spectra is None else reference_spectra
    if reference_spectra is None:
        for m_ref in (0, step, 2*step):
            print('Solving NSaxi spectrum for m={}'.format(m_ref), flush=True)
            axi = NSaxi(nr_axi, rmin=0, rmax=rmax)
            axi.set_basestate(state(axi.r, m_ref, **params))
            spectra[m_ref], _ = axi.solve_eig(finite_only=True)

    print('Starting global 2D KH comparison', flush=True)
    kh = None
    cyl = None
    values = np.array([], dtype=complex)
    try:
        pair = kh_pair(nr, nr_axi, ntheta, degrees, m=m, rmin=rmin, rmax=rmax,
                       mach=mach, thickness=thickness, kx=kx, strength=strength, width=width,
                       ux_inner_bc=ux_inner_bc, nev=nev)
        cyl = pair['cyl']
        values = pair['global_values']
        kh = dict(omega1=pair['omega1'], omega2=pair['omega2'], q1=pair['q1'],
                  q2=pair['q2'], r1=pair['axi'].r, rho1=pair['axi']._basestate['rho'],
                  temperature1=pair['axi']._basestate['P']/pair['axi']._basestate['rho'],
                  global_vector=pair['global_vector'], angular_fraction=pair['angular_fraction'],
                  residual=pair['residual2'], m=m)
        print('Global m={} KH candidates: NSaxi {}, NScyl {}; |Δω|={:.3e}; angular fraction {:.1%}; residual {:.2e}'.format(
            m, kh['omega1'], kh['omega2'], abs(kh['omega2']-kh['omega1']), pair['angular_fraction'], pair['residual2']))
    except ValueError as exc:
        print('No global m={} KH candidate: {}'.format(m, exc))
    if cyl is None:
        cyl = setup_cyl(nr, ntheta, degrees, rmin, rmax, mach, thickness, kx,
                        strength, width, ux_inner_bc)
    if fourier_spectrum:
        if cyl._B is None:
            cyl.compute_operators()
        # Reflection maps +/- modes isospectrally for this particular base.
        all_values = []
        for harmonic in range(ntheta//2 + 1):
            A, M, _ = fourier_block(cyl, harmonic)
            block_values = la.eigvals(A, M)
            block_values = block_values[np.isfinite(block_values)]
            all_values.append(block_values)
            if harmonic and not (ntheta % 2 == 0 and harmonic == ntheta//2):
                all_values.append(block_values.copy())
            print('NScyl angular block {}/{}: {} finite eigenvalues'.format(
                harmonic, ntheta//2, len(block_values)), flush=True)
        values = np.concatenate(all_values)
    return cyl, spectra, values, kh


def plot_results(operator, spectra, values, kh, fourier_spectrum=False):
    candidates = [] if kh is None else (kh if isinstance(kh, list) else [kh])
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    for ax in axes:
        label = 'NScyl full spectrum (Fourier blocks)' if fourier_spectrum else 'NScyl global eigenvalues near shift'
        ax.scatter(values.real, values.imag, s=70, color='black', alpha=0.1, label=label)
        for m, spectrum in spectra.items():
            ax.scatter(spectrum.real, spectrum.imag, marker='x', s=60, alpha=0.9, label='NSaxi m={}'.format(m))
        for kh in candidates:
            for key, marker, color, label in (('omega1', 'o', 'gold', 'NSaxi KH candidate'),
                                      ('omega2', '*', 'magenta', 'NScyl KH candidate')):
                omega = kh[key]
                ax.scatter([omega.real], [omega.imag], s=250, marker=marker, c=color,
                           edgecolors='black', alpha=0.4, label='{} m={}'.format(label, kh['m']), zorder=5)
        ax.axhline(0, color='0.7', lw=0.7)
        ax.set(xlabel=r'$\Re(\omega)$', ylabel=r'$\Im(\omega)$')
    axes[0].set_title('NSaxi spectra and ' + ('full NScyl spectrum' if fourier_spectrum else 'selected NScyl eigenvalues'))
    axes[0].legend(fontsize='small')
    axes[1].set_title('Jet-frequency region')
    axes[1].set_xlim(-0.1, operator._basestate['kx']*1.1)
    axes[1].set_ylim(-0.3, 0.5)

    base_fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    ax.plot(operator.r, operator._basestate['Ux'][:, 0])
    ax.axvline(1, color='0.5', linestyle=':')
    ax.set(xlabel='r', ylabel=r'$U_x$', title='Axial jet base flow')
    figures = [fig, base_fig]
    for kh in candidates:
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
        mode_fig.suptitle('m={} KH candidates: NSaxi {:.5g}, NScyl {:.5g}'.format(kh['m'], kh['omega1'], kh['omega2']))
        figures.append(mode_fig)
        if kh['m'] != 0:
            figures.append(plot_velocity_maps(operator, kh))
        else:
            print('Skipping 2D eigenvector maps: the identified mode has m=0.', flush=True)
    if not candidates:
        print('Skipping eigenvector plots: no KH candidate was identified.', flush=True)
    return figures


def plot_velocity_maps(operator, kh):
    """Plot the identified full 2D eigenvector, not its Fourier projection.

    One shared phase and amplitude normalisation is applied to ux and utheta,
    preserving their relative amplitude. The field is shown at axial x=t=0
    in Cartesian cross-section coordinates (r cos(theta), r sin(theta)).
    """
    q = kh['global_vector'][:5*operator.dim].reshape(5, operator.nr, operator.ntheta)
    ux, utheta = q[1], q[3]
    scale = max(np.max(abs(ux)), np.max(abs(utheta)))
    if scale == 0:
        raise ValueError('identified eigenvector has zero axial and azimuthal velocity')
    reference = ux.flat[np.argmax(abs(ux))] if np.max(abs(ux)) > 0 else utheta.flat[np.argmax(abs(utheta))]
    phase = np.exp(-1j*np.angle(reference))/scale
    ux, utheta = ux*phase, utheta*phase
    theta = np.r_[operator.theta, operator.theta[0] + operator.ntheta*operator.angular.h]
    radius, angle = np.meshgrid(operator.r, theta, indexing='ij')
    cross_x, cross_y = radius*np.cos(angle), radius*np.sin(angle)
    # Focus on the jet; the computed field still extends to operator.r[-1].
    view_radius = min(max(3., operator.r[1]), operator.r[-1])
    visible = radius <= view_radius
    x_bounds = (cross_x[visible].min(), cross_x[visible].max())
    y_bounds = (cross_y[visible].min(), cross_y[visible].max())
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    for row, (field, label) in enumerate(((ux, r"$u_x'$"), (utheta, r"$u_\theta'$"))):
        for column, (part, title) in enumerate(((np.real, 'Real'), (np.imag, 'Imaginary'))):
            periodic_field = np.concatenate((part(field), part(field[:, :1])), axis=1)
            mesh = axes[row, column].pcolormesh(cross_x, cross_y, periodic_field,
                                                 shading='gouraud', cmap='RdBu_r', vmin=-1, vmax=1)
            axes[row, column].set(xlabel=r'$r\cos\theta$', ylabel=r'$r\sin\theta$',
                                  title='{} {}'.format(title, label), aspect='equal')
            axes[row, column].set_xlim(*x_bounds)
            axes[row, column].set_ylim(*y_bounds)
            fig.colorbar(mesh, ax=axes[row, column], label='shared normalisation')
    fig.suptitle('Global eigenvector at x=t=0: m={}, ω={:.5g}, target angular fraction {:.1%}, residual {:.1e}; view r≤{:.1f}'.format(
        kh['m'], kh['omega2'], kh['angular_fraction'], kh['residual'], view_radius))
    return fig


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
    parser.add_argument('--m', type=int, nargs='+', default=None,
                        help='target mode(s); default: 0, 360/degrees, 2*360/degrees')
    parser.add_argument('--thickness', type=float, default=0.2)
    parser.add_argument('--kx', type=float, default=1.0)
    parser.add_argument('--ux-inner-bc', choices=('dirichlet', 'neumann'), default='neumann')
    parser.add_argument('--save-prefix')
    parser.add_argument('--no-plot', action='store_true')
    parser.add_argument('--levels', nargs='+', type=int, default=[32, 48, 64], help='radial convergence grids')
    study = parser.add_mutually_exclusive_group()
    study.add_argument('--convergence', action='store_true', help='run the radial grid-convergence study')
    study.add_argument('--no-convergence', dest='convergence', action='store_false', help=argparse.SUPPRESS)
    parser.set_defaults(convergence=False)
    parser.add_argument('--nev', type=int, default=4, help='global NScyl eigenpairs near the shift (default: 4)')
    parser.add_argument('--fourier-spectrum', action='store_true', help='also compute the full axisymmetric-base spectrum with Fourier blocks')
    args = parser.parse_args()
    if args.nev < 1:
        parser.error('--nev must be positive')
    if not np.all(np.isfinite([args.degrees, args.mach, args.thickness, args.kx])) or min(args.degrees, args.mach, args.thickness, args.kx) <= 0:
        parser.error('degrees, mach, thickness and kx must be finite and positive')
    factor = 360/args.degrees
    if not np.isclose(factor, round(factor)) or factor < 1:
        parser.error('degrees must be a positive divisor of 360')
    step = int(round(factor))
    modes = args.m if args.m is not None else [0, step, 2*step]
    kh_candidates, global_values = [], []
    fourier_values = None
    for index, m in enumerate(modes):
        if m and abs(m/step) > 0 and args.ntheta/abs(m/step) < 8:
            print('Warning: m={} has only {:.1f} angular points per wave; refine ntheta.'.format(
                m, args.ntheta/abs(m/step)), flush=True)
        try:
            operator, spectra, values, kh = compute_comparison(
                args.nr, args.nr_axi, args.ntheta, args.degrees, args.rmin, args.rmax,
                args.mach, args.thickness, args.kx, args.ux_inner_bc, args.cluster_strength, args.cluster_width,
                args.nev, args.fourier_spectrum and index == 0, m,
                spectra if index else None)
        except ValueError as exc:
            parser.error(str(exc))
        if args.fourier_spectrum and index == 0:
            fourier_values = values
        else:
            global_values.append(values)
        if kh is not None:
            kh_candidates.append(kh)
    values = fourier_values if args.fourier_spectrum else np.concatenate(global_values)
    print('NScyl {}: {} eigenvalues; NSaxi modes {}'.format(
        'full Fourier-block spectrum' if args.fourier_spectrum else 'global solve near shift', len(values), list(spectra)))
    print('KH matching uses growth and eigenvalue proximity; verify eigenfunction and grid convergence.')
    conv = None
    if args.convergence:
        print('Starting grid-convergence calculations', flush=True)
        factor = 360/args.degrees
        if not np.isclose(factor, 2):
            print('Convergence compares admissible sector modes m=0 and m={}'.format(int(round(factor))))
        conv = convergence(args.levels, [0, int(round(factor))], args.ntheta, args.degrees,
                           rmin=args.rmin, rmax=args.rmax, mach=args.mach, thickness=args.thickness,
                           kx=args.kx, strength=args.cluster_strength, width=args.cluster_width,
                           ux_inner_bc=args.ux_inner_bc, nev=args.nev)
    if not args.no_plot:
        print('Preparing figures', flush=True)
        figures = plot_results(operator, spectra, values, kh_candidates, args.fourier_spectrum)
        suffixes = ['spectrum', 'base-flow']
        for candidate in kh_candidates:
            suffixes.append('kh-m{}-radial'.format(candidate['m']))
            if candidate['m'] != 0:
                suffixes.append('kh-m{}-velocity-maps'.format(candidate['m']))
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
