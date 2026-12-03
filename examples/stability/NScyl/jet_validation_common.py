"""Shared setup and Fourier reduction for the cylindrical jet examples."""
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from aerokit.common.numcompactfd import ClusteredMapping
from aerokit.stability.NS import NSaxi, NScyl


def state(r, m=0, mach=0.8, thickness=0.2, kx=1.0):
    """Isothermal jet; Uj=1, rho=1, quiescent ambient, shear midpoint r=1."""
    gamma = 1.4
    center_velocity = 0.5*(1 + np.tanh(1/thickness))
    pressure = (center_velocity/mach)**2/gamma
    return dict(kx=kx, m=m, rho=np.ones_like(r), P=np.full_like(r, pressure),
                Ux=0.5*(1-np.tanh((r-1)/thickness)), gamma=gamma)


def select_kh(values, kx):
    candidates = np.flatnonzero((values.real > 0) & (values.real < kx) & (values.imag > 1e-5))
    return None if not len(candidates) else candidates[np.argmax(values[candidates].imag)]


def fourier_block(operator, harmonic):
    """Project an axisymmetric-base pencil onto one angular Fourier harmonic.

    NScyl stores z = [q, q_r, q_theta], each with five variables on an
    (nr, ntheta) grid, and solves B z = -i omega M z. For an axisymmetric
    base, Fourier harmonics are invariant subspaces. With the discrete phase
    phi_j = exp(2*pi*i*harmonic*j/ntheta), ``lift`` maps a radial vector to
    z(r,theta) = z_hat(r)*phi(theta). Projection by lift^H/ntheta produces
    the exact radial block of the *discrete* compact operator; it retains the
    modified angular wavenumber and periodic Nyquist behaviour.

    Eliminate q_r and q_theta from the two algebraic compact-derivative
    constraints, then eliminate physical boundary values using the boundary
    equations. Return (A, M, transform), where A v = omega M v and transform
    reconstructs the 5*nr physical variables from the interior vector v.
    The radial matrices are dense after elimination; the 2D pencil stays sparse.
    This reduction is not valid for a base that varies with theta, since it
    couples different harmonics. Boundary elimination requires an invertible
    boundary block.
    """
    nr, nt = operator.nr, operator.ntheta
    # The 15*nr radial unknowns retain the same [q, q_r, q_theta] ordering.
    phase = np.exp(2j*np.pi*harmonic*np.arange(nt)/nt)
    lift = sp.kron(sp.eye(15*nr, format='csc'), sp.csc_matrix(phase[:, None]), format='csc')
    projected = (lift.conj().T @ operator._B @ lift / nt).tocsc()
    mass = (lift.conj().T @ operator._At @ lift / nt).tocsc()
    n = 5*nr
    # In each constraint C_q q + C_d d = 0, d = (-C_d)^-1 C_q q.
    # Substitute into the five physical equations, without an explicit inverse.
    qblock = projected[:n, :n].toarray()
    for offset in (n, 2*n):
        coupling = projected[:n, offset:offset+n]
        constraint = projected[offset:offset+n, :n].toarray()
        metric = -projected[offset:offset+n, offset:offset+n]
        qblock += coupling @ spla.splu(metric.tocsc()).solve(constraint)
    # Boundary equations are algebraic rows: Q_bb q_b + Q_bi q_i = 0.
    # Build the map q = transform @ q_i and retain only interior equations.
    boundary = np.concatenate([v*nr + np.array([0, nr-1]) for v in range(5)])
    interior = np.setdiff1d(np.arange(n), boundary)
    transform = np.zeros((n, interior.size), dtype=complex)
    transform[interior, :] = np.eye(interior.size)
    transform[boundary, :] = -la.solve(qblock[np.ix_(boundary, boundary)],
                                       qblock[np.ix_(boundary, interior)])
    # B z = -i omega M z is equivalent to i B z = omega M z.
    return 1j*qblock[interior, :] @ transform, mass[interior, :n] @ transform, transform


def setup_cyl(nr, ntheta, degrees=180, rmin=0.02, rmax=10., mach=0.8,
              thickness=0.2, kx=1., strength=2., width=0.5, ux_inner_bc='neumann'):
    mapping = None if strength == 0 else ClusteredMapping(rmin, rmax, center=1., width=width, strength=strength)
    op = NScyl(nr, ntheta, rmin, rmax, delta_theta=np.deg2rad(degrees),
               ux_inner_bc=ux_inner_bc, radial_mapping=mapping)
    op.set_basestate(state(op.r, mach=mach, thickness=thickness, kx=kx))
    return op


def kh_pair(nr, nr_axi, ntheta, degrees, m=0, rmin=0.02, rmax=10., mach=0.8,
            thickness=0.2, kx=1., strength=2., width=0.5, reference=None,
            nev=12, min_mode_fraction=0.5, ux_inner_bc='neumann'):
    """Match an NSaxi mode to a global NScyl eigenpair after angular FFT.

    No Fourier subspace is imposed on the global solve. Frequencies are
    targeted near the 1D candidate; an eigenpair is accepted only if its
    physical-variable angular energy contains enough of |m|. For m>0 the
    +m and -m energies are combined, since they may mix in a degenerate
    eigenspace. The returned radial profile is the stronger Fourier component.
    """
    print('KH comparison m={}, NScyl nr={} ntheta={}, NSaxi nr={}: assembling operators'.format(
        m, nr, ntheta, nr_axi), flush=True)
    cyl = setup_cyl(nr, ntheta, degrees, rmin, rmax, mach, thickness, kx, strength, width, ux_inner_bc)
    cyl.compute_operators()
    axi = NSaxi(nr_axi, rmin=0, rmax=rmax)
    axi.set_basestate(state(axi.r, m, mach, thickness, kx))
    print('Solving NSaxi m={} reference spectrum'.format(m), flush=True)
    vals1, vecs1 = axi.solve_eig(finite_only=True)
    if reference is None:
        i1 = select_kh(vals1, kx)
    else:
        candidates = np.flatnonzero((vals1.real > 0) & (vals1.real < kx) & (vals1.imag > 0))
        i1 = candidates[np.argmin(abs(vals1[candidates]-reference))] if len(candidates) else None
    if i1 is None:
        raise ValueError('no growing downstream NSaxi candidate at this resolution')
    step = 360/degrees
    if not np.isclose(m/step, round(m/step)) or abs(m/step) >= ntheta/2:
        raise ValueError('m is not a resolved periodic sector harmonic')
    sigma = vals1[i1] + 0.02j
    print('Solving global NScyl problem near NSaxi candidate {}'.format(vals1[i1]), flush=True)
    vals2, vecs2 = cyl.solve_eig(nev=nev, sigma=sigma,
                                 progress=lambda message: print('  ' + message, flush=True))
    print('Analysing angular content of {} global eigenpairs'.format(len(vals2)), flush=True)
    harmonic = int(round(m/step))
    targets = [harmonic % ntheta] if m == 0 else [harmonic % ntheta, (-harmonic) % ntheta]
    candidates = []
    unexamined = set(np.flatnonzero(np.isfinite(vals2) & (vals2.imag > 0)).tolist())
    while unexamined:
        j = min(unexamined, key=lambda index: abs(vals2[index] - vals1[i1]))
        # The centred angular operator has an m=0/Nyquist degeneracy; ARPACK
        # can return arbitrary mixtures. Only combine eigenvectors with nearly
        # equal eigenvalues, then verify the resulting full-pencil residual.
        group = sorted(k for k in unexamined if abs(vals2[k]-vals2[j]) <= 1e-8*max(1., abs(vals2[j])))
        unexamined.difference_update(group)
        basis = vecs2[:, group]
        physical = basis[:5*cyl.dim, :]
        U, singular, Vh = la.svd(physical, full_matrices=False)
        rank = np.count_nonzero(singular > singular[0]*1e-10)
        if not rank:
            continue
        U, singular, Vh = U[:, :rank], singular[:rank], Vh[:rank, :]
        angular = np.fft.fft(U.reshape(5, nr, ntheta, rank), axis=2) / np.sqrt(ntheta)
        target = angular[:, :, targets, :].reshape(-1, rank)
        _, rotation = la.eigh(target.conj().T @ target)
        coefficients_basis = Vh.conj().T @ (rotation[:, -1] / singular)
        full = basis @ coefficients_basis
        full /= np.linalg.norm(full)
        bq, mq = cyl._B @ full, cyl._At @ full
        denom = np.vdot(mq, mq)
        if abs(denom) == 0:
            continue
        omega = np.vdot(mq, 1j*bq)/denom
        residual = np.linalg.norm(1j*bq - omega*mq)/(np.linalg.norm(bq)+abs(omega)*np.linalg.norm(mq))
        physical = full[:5*cyl.dim].reshape(5, nr, ntheta)
        coefficients = np.fft.fft(physical, axis=2) / ntheta
        energy = np.sum(abs(coefficients)**2, axis=(0, 1))
        fraction = energy[targets].sum()/energy.sum()
        if fraction >= min_mode_fraction and residual < 1e-7:
            candidates.append((omega, full, residual, fraction, coefficients, energy))
    if not candidates:
        raise ValueError('global solve found no growing |m|={} candidate with angular fraction >= {:.2f}; increase nev or adjust shift'.format(m, min_mode_fraction))
    omega2, full, residual, fraction, coefficients, energy = min(candidates, key=lambda item: abs(item[0] - vals1[i1]))
    dominant = targets[np.argmax(energy[targets])]
    q2 = coefficients[:, :, dominant].reshape(5*nr)
    m_dominant = int(np.fft.fftfreq(ntheta)[dominant]*ntheta)*step
    return dict(axi=axi, cyl=cyl, omega1=vals1[i1], omega2=omega2,
                q1=vecs1[:, i1], q2=q2, m=m, residual2=residual,
                angular_fraction=fraction, dominant_m=m_dominant,
                global_vector=full, global_values=vals2, shift=sigma)


def convergence(levels, modes, ntheta, degrees, nr_axi_factor=2, **params):
    """Continue growing candidates in frequency; report failures explicitly."""
    results = {}
    for m in modes:
        reference = None
        results[m] = []
        for nr in levels:
            try:
                pair = kh_pair(nr, nr_axi_factor*nr+1, ntheta, degrees, m=m,
                               reference=reference, **params)
            except ValueError as exc:
                print('m={} nr={}: {}'.format(m, nr, exc), flush=True)
                continue
            reference = pair['omega1']
            results[m].append(pair)
            print('m={} nr={} nr_axi={} NSaxi={} NScyl={} |difference|={:.3e} residual={:.2e} angular fraction={:.1%} dominant m={:g}'.format(
                m, nr, nr_axi_factor*nr+1, pair['omega1'], pair['omega2'],
                abs(pair['omega1']-pair['omega2']), pair['residual2'], pair['angular_fraction'], pair['dominant_m']), flush=True)
    return results


def plot_convergence(results):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for m, pairs in results.items():
        if not pairs:
            continue
        for key, style, label in (('omega1', 'o-', 'NSaxi'), ('omega2', 's--', 'NScyl')):
            n = [p['axi'].dim if key == 'omega1' else p['cyl'].nr for p in pairs]
            omega = np.array([p[key] for p in pairs])
            axes[0].plot(n, omega.real, style, label='{} m={}'.format(label, m))
            axes[1].plot(n, omega.imag, style, label='{} m={}'.format(label, m))
    for ax, label in zip(axes, (r'$\Re(\omega)$', r'$\Im(\omega)$')):
        ax.set(xlabel='radial points in each solver', ylabel=label)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize='small')
    fig.suptitle('Frequency continuation: candidates require eigenfunction verification')
    return fig


def plot_grid_comparison(sets):
    """Show both compact grids and the common 1D reference at each level."""
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    colors = {'regular': 'C0', 'clustered': 'C1'}
    for grid, results in sets.items():
        pairs = results.get(0, [])
        if not pairs:
            continue
        n = np.array([pair['cyl'].nr for pair in pairs])
        omega = np.array([pair['omega2'] for pair in pairs])
        for ax, y in zip(axes[:2], (omega.real, omega.imag)):
            ax.plot(n, y, 's--', color=colors[grid], label='NScyl ' + grid)
        axes[2].scatter(omega.real, omega.imag, marker='s', s=55, color=colors[grid],
                        label='NScyl ' + grid, zorder=3)
        for nr, value in zip(n, omega):
            axes[2].annotate(str(nr), (value.real, value.imag), xytext=(4, 4), textcoords='offset points')
    pairs = next((result.get(0, []) for result in sets.values() if result.get(0)), [])
    if pairs:
        n = np.array([pair['axi'].dim for pair in pairs])
        omega = np.array([pair['omega1'] for pair in pairs])
        for ax, y in zip(axes[:2], (omega.real, omega.imag)):
            ax.plot(n, y, 'x-', color='black', label='NSaxi')
        axes[2].scatter(omega.real, omega.imag, marker='x', s=70, color='black', label='NSaxi')
        for nr, value in zip(n, omega):
            axes[2].annotate(str(nr), (value.real, value.imag), xytext=(4, -10), textcoords='offset points')
    for ax, label in zip(axes[:2], (r'$\Re(\omega)$', r'$\Im(\omega)$')):
        ax.set(xlabel='radial points in each solver', ylabel=label)
    axes[2].set(xlabel=r'$\Re(\omega)$', ylabel=r'$\Im(\omega)$', title='Each candidate eigenvalue')
    for ax in axes:
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize='small')
    fig.suptitle('m=0 KH candidates: labels show radial point counts')
    return fig


def plot_mesh_spacing(sets):
    """Plot Δr between adjacent nodes at their midpoints on the finest common grid."""
    import matplotlib.pyplot as plt
    common = set.intersection(*(set(pair['cyl'].nr for pair in sets[name].get(0, []))
                                for name in ('regular', 'clustered')))
    if not common:
        raise ValueError('no common successful radial resolution for mesh comparison')
    finest = max(common)
    regular = next(pair for pair in sets['regular'][0] if pair['cyl'].nr == finest)
    clustered = next(pair for pair in sets['clustered'][0] if pair['cyl'].nr == finest)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for op, label in ((regular['cyl'], 'NScyl regular'),
                      (clustered['cyl'], 'NScyl clustered'),
                      (clustered['axi'], 'NSaxi Chebyshev')):
        r = np.asarray(op.r)
        spacing = np.diff(r)
        midpoint = (r[:-1] + r[1:])/2
        for ax in axes:
            ax.semilogy(midpoint, spacing, marker='o', markersize=3, linewidth=1,
                        label='{} ({} points)'.format(label, len(r)))
    for ax in axes:
        ax.axvline(1., color='0.5', linestyle=':', label='shear-layer midpoint')
        ax.set(xlabel=r'$r$ (cell midpoint)', ylabel=r'$\Delta r$')
        ax.grid(True, which='both', alpha=0.3)
    axes[0].set_title('Full radial domain')
    axes[1].set_title('Jet shear-layer region')
    axes[1].set_xlim(0, min(2., clustered['cyl'].r[-1]))
    axes[0].legend(fontsize='small')
    fig.suptitle('Radial spacing on finest common validation level')
    return fig


def plot_mode_pair(pair):
    """Compare independently normalised primitive-variable magnitudes."""
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    axi, cyl = pair['axi'], pair['cyl']
    for ax, component, label in zip(axes.flat, (1, 2, 0, 'p'), (r'$u_x$', r'$u_r$', r'$\rho$', r'$p$')):
        for op, q, name in ((axi, pair['q1'], 'NSaxi'), (cyl, pair['q2'], 'NScyl')):
            n = len(op.r)
            rho = op._basestate['rho']
            pressure = op._basestate['P']
            if rho.ndim == 2:
                rho, pressure = rho[:, 0], pressure[:, 0]
            v = (pressure/rho)*q[:n] + rho*q[4*n:5*n] if component == 'p' else q[component*n:(component+1)*n]
            scale = np.max(abs(v))
            ax.plot(op.r, abs(v)/scale if scale else abs(v), marker='o', markersize=3,
                    linewidth=1, label='{} ({} points)'.format(name, n))
        ax.axvline(1, color='0.5', linestyle=':')
        ax.set(xlabel='r', ylabel='normalised |{}|'.format(label))
        ax.legend()
    fig.suptitle('m={} candidates: NSaxi {:.5g}, NScyl {:.5g}'.format(pair['m'], pair['omega1'], pair['omega2']))
    return fig
