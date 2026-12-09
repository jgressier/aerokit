"""Global temporal stability of periodic, non-axisymmetric axial jets.

NScyl is inviscid, assumes uniform pressure and excludes the axis. Periodic
sector boundaries restrict perturbations to the same periodicity as the base
flow; they do not represent all possible Floquet phases.
Nyquist fractions are unweighted discrete Fourier vector-norm fractions,
not physical energies; small residuals do not establish grid convergence.
"""
import argparse
import numpy as np
import matplotlib.pyplot as plt

from aerokit.stability.NS import NScyl
from aerokit.common.numcompactfd import ClusteredMapping


def parser(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument('--n', type=int, default=6, help='number of sectors/jets')
    p.add_argument('--delta', type=float, default=0.1, help='tanh shear-layer thickness parameter')
    p.add_argument('--nr', type=int, default=121)
    p.add_argument('--ntheta', type=int, default=61)
    p.add_argument('--rmin', type=float, default=0.05)
    p.add_argument('--rmax', type=float, default=2.5)
    p.add_argument('--cluster-strength', type=float, default=3.0,
                   help='radial clustering strength around r=1; 0 gives a uniform grid')
    p.add_argument('--cluster-width', type=float, default=0.4,
                   help='radial width of the cluster around r=1')
    p.add_argument('--kx', type=float, default=1.0)
    p.add_argument('--mach', type=float, default=0.8, help='reference Mach based on unit velocity')
    p.add_argument('--nev', type=int, default=40, help='number of eigenpairs near the shift')
    p.add_argument('--sigma', type=complex, default=0.5+0.1j, help='target complex frequency')
    p.add_argument('--save', help='save overview and a separate -modes figure')
    p.add_argument('--no-plot', action='store_true')
    return p


def run(a, p, velocity_profile, ux_inner_bc):
    if (a.n < 2 or a.delta <= 0 or a.mach <= 0 or not 0 < a.rmin < 1 < a.rmax
            or a.cluster_strength < 0 or a.cluster_width <= 0):
        p.error('n >= 2, delta > 0, mach > 0, 0 < rmin < 1 < rmax, '
                'cluster-strength >= 0 and cluster-width > 0 are required')
    mapping = ClusteredMapping(a.rmin, a.rmax, center=1.0, width=a.cluster_width,
                               strength=a.cluster_strength)
    op = NScyl(a.nr, a.ntheta, a.rmin, a.rmax, delta_theta=2*np.pi/a.n,
               ux_inner_bc=ux_inner_bc,
               radial_mapping=mapping)
    r, theta = op.r[:, None], op.theta[None, :]
    velocity = velocity_profile(r, theta)
    gamma = 1.4
    op.set_basestate(dict(kx=a.kx, rho=1., P=1/(gamma*a.mach**2), Ux=velocity, gamma=gamma))
    print('sector = {:.6g} degrees; grid {} x {}'.format(360/a.n, a.nr, a.ntheta), flush=True)
    dr = np.diff(op.r)
    midpoint = (op.r[:-1] + op.r[1:])/2
    print('radial spacing: near r=1 {:.5g}; min {:.5g}; max {:.5g}'.format(
        dr[np.argmin(abs(midpoint-1))], dr.min(), dr.max()), flush=True)
    print('sampled max Ux = {:.10g} (Mach based on Uref=1)'.format(velocity.max()), flush=True)
    print('Solving inviscid NScyl; periodic disturbances only; rmin > 0.', flush=True)
    values, vectors = op.solve_eig(nev=a.nev, sigma=a.sigma,
                                   progress=lambda message: print('  '+message, flush=True))
    finite = np.flatnonzero(np.isfinite(values))
    if not finite.size:
        raise RuntimeError('no finite eigenvalues returned')
    unstable = finite[values[finite].imag > 1.e-8]
    unstable = unstable[np.argsort(-values[unstable].imag)]
    print('Unstable eigenvalues, sorted by decreasing growth:', flush=True)
    for rank, j in enumerate(unstable, 1):
        v = vectors[:, j]
        bv, mv = op._B @ v, op._At @ v
        residual = np.linalg.norm(1j*bv-values[j]*mv)/(np.linalg.norm(bv)+abs(values[j])*np.linalg.norm(mv))
        q = v[:5*op.dim].reshape(5, op.nr, op.ntheta)
        spectrum = np.fft.fft(q, axis=2)
        energy = np.sum(np.abs(spectrum)**2, axis=(0, 1))
        nyquist = energy[op.ntheta//2]/energy.sum() if op.ntheta % 2 == 0 else 0.
        pressure = (1/(gamma*a.mach**2))*q[0] + q[4]
        pspec = np.fft.fft(pressure, axis=1)
        penergy = np.sum(np.abs(pspec)**2, axis=0)
        pnyquist = (penergy[op.ntheta//2]/penergy.sum()
                    if op.ntheta % 2 == 0 and penergy.sum() > 0 else 0.)
        diagnostic = ('{:.1%}/{:.1%}{}'.format(nyquist, pnyquist,
                      ' [grid-scale content]' if max(nyquist, pnyquist) > 0.1 else '')
                      if op.ntheta % 2 == 0 else 'n/a (odd angular grid)')
        print('{:2d}: omega = {:+.8f}{:+.8f}j  residual = {:.3e}  Nyquist all/p = {}'.format(
            rank, values[j].real, values[j].imag, residual, diagnostic))
    print('{} finite eigenvalues; {} unstable. Only eigenvalues near the shift are sampled.'.format(
        len(finite), len(unstable)))
    print('Nyquist fractions use unweighted physical-variable vector norms; refine grids and check mode shapes.')
    if len(unstable) < 5:
        print('Only {} unstable modes found; try a different shift or more eigenpairs.'.format(len(unstable)))
    if not a.no_plot:
        fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
        radial_edges = np.r_[op.r[0], (op.r[:-1] + op.r[1:])/2, op.r[-1]]
        angular_step = 2*np.pi/(a.n*a.ntheta)
        angular_edges = (np.arange(a.ntheta+1) - 0.5)*angular_step
        rr, tt = np.meshgrid(radial_edges, angular_edges, indexing='ij')
        xx, yy = rr*np.cos(tt), rr*np.sin(tt)
        im = axes[0].pcolormesh(xx, yy, velocity, shading='flat', cmap='viridis')
        fig.colorbar(im, ax=axes[0], label='Ux')
        axes[0].set_aspect('equal')
        axes[0].set(xlabel='y', ylabel='z', title='Base axial velocity')
        axes[1].scatter(values[finite].real, values[finite].imag, color='0.65', label='computed')
        axes[1].scatter(values[unstable[:5]].real, values[unstable[:5]].imag,
                        color='C3', label='five largest growth rates')
        for rank, j in enumerate(unstable[:5], 1):
            axes[1].annotate(str(rank), (values[j].real, values[j].imag), xytext=(4, 4), textcoords='offset points')
        axes[1].axhline(0, color='0.5', lw=0.8)
        axes[1].set(xlabel='Re(omega)', ylabel='Im(omega)', title='Eigenvalues near shift')
        axes[1].grid(alpha=0.3)
        axes[1].legend()
        modes_fig = None
        if len(unstable):
            selected = unstable[:5]
            modes_fig, mode_axes = plt.subplots(len(selected), 2, figsize=(10, 3*len(selected)),
                                                squeeze=False, constrained_layout=True)
            for rank, j in enumerate(selected):
                q = vectors[:5*op.dim, j].reshape(5, op.nr, op.ntheta)
                ux = q[1]
                pivot = ux.flat[np.argmax(np.abs(ux))]
                phase = np.exp(-1j*np.angle(pivot))
                pressure = (1/(gamma*a.mach**2))*q[0] + q[4]
                for col, (component, label) in enumerate(((ux, 'ux'), (pressure, 'pressure'))):
                    scale = np.max(np.abs(component))
                    field = np.real(component*phase)/(scale if scale else 1.)
                    image = mode_axes[rank, col].pcolormesh(xx, yy, field, shading='flat',
                                                           cmap='RdBu_r', vmin=-1, vmax=1)
                    modes_fig.colorbar(image, ax=mode_axes[rank, col], label='normalized real part')
                    mode_axes[rank, col].set_aspect('equal')
                    mode_axes[rank, col].set(xlabel='y', ylabel='z',
                        title='mode {}: {}   ω={:.4f}{:+.4f}i'.format(rank+1, label, values[j].real, values[j].imag))
        if a.save:
            fig.savefig(a.save, dpi=160)
            print('Saved {}'.format(a.save))
            if modes_fig is not None:
                from pathlib import Path
                path = Path(a.save)
                mode_path = path.with_name(path.stem + '-modes' + path.suffix)
                modes_fig.savefig(mode_path, dpi=160)
                print('Saved {}'.format(mode_path))
        else:
            plt.show()
    return op, values, vectors
