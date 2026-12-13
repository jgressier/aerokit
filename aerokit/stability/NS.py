"""
The ``NS`` module
=========================

Provides local compressible stability equations

:Example:

>>> import aerokit.stability.NS as NS

Available functions
-------------------

    .. note::
"""

import numpy as np
from collections.abc import Mapping
from time import perf_counter
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from aerokit.common.numcompactfd import CompactFiniteDifference
from aerokit.stability._base import LinOperator


class NSaxi(LinOperator):

    req_keys = ["kx", "m", "rho", "P", "Ux", "gamma"]

    def __init__(self, n, rmin=0.0, rmax=None, basestate=None, mapping=None) -> None:
        super().__init__(n, xmin=rmin, xmax=rmax)
        self._mapping = mapping
        if mapping is not None:
            self._r = mapping.xi_to_x(self._diffop.xi)[::-1]
        if basestate is not None:
            self.set_basestate(basestate)
        # if not provided, may be initialized later

    def set_basestate(self, state):
        super().set_basestate(state)
        self.nvar = 5
        # vars are perturbations of rho, ux, ur, utheta, rT

    @property
    def r(self):
        return self._diffop.x if self._mapping is None else self._r

    @property
    def x(self):
        return self.r

    def _radial_matder(self, order):
        if self._mapping is None:
            return self._diffop.matder(order)
        self._diffop.compute_matder(order)
        derivatives = self._mapping.transform_derivative_matrices(self._diffop._matder)
        return derivatives[::-1, ::-1, order - 1]

    def compute_operators(self):
        """
        compute operators for linearized
        given primitive variables P, linearized operator is
        At dP/dt + B1 dP/dr + B0 P = 0
        """
        D = self._radial_matder(1)
        n = self.dim
        N = self.dim * self.nvar
        irho = slice(0, n)
        iux = slice(n, 2 * n)
        iur = slice(2 * n, 3 * n)
        iut = slice(3 * n, 4 * n)
        irT = slice(4 * n, N)
        if not np.isclose(self.r[0], 0.0):
            raise ValueError("NSaxi requires the radial grid to start at the axis (r = 0)")
        rcorr = np.maximum(
            self.r, self.r[1] / 10.0
        )  # alias for cylindrical coordinates and corrected to avoid zero
        # parameters
        kx, m = self._basestate['kx'], self._basestate['m']
        gam = self._basestate['gamma']
        # base state and derivatives
        rho, Ux, P = (self._basestate[var] for var in ['rho', 'Ux', 'P'])
        # Compute base-flow gradients with the operator differentiation matrix.
        drho = D @ rho
        dUx = D @ Ux
        dT = D @ (P / rho)
        # order is rho, ux, ur, utheta, rT
        self._At = np.eye(N)
        # B0
        # self._B0 = np.zeros((N, N))
        self._B0 = 1j * kx * np.diag(np.tile(Ux, self.nvar))  # i*kx*Ux on diagonal
        # continuity
        self._B0[irho, iux] += 1j * kx * np.diag(rho)
        self._B0[irho, iur] += np.diag(drho + rho / rcorr)
        self._B0[irho, iut] += 1j * m * np.diag(rho / rcorr)
        # momentum ux
        self._B0[iux, irho] += 1j * kx * np.diag(P / rho**2)
        self._B0[iux, iur] += np.diag(dUx)
        self._B0[iux, irT] += 1j * kx * np.eye(n)
        # momentum ur
        self._B0[iur, irho] = np.diag(dT / rho)
        self._B0[iur, irT] = np.diag(drho / rho)
        # momentum utheta
        self._B0[iut, irho] = 1j * m * np.diag(P / rho**2 / rcorr)
        self._B0[iut, irT] = 1j * m * np.diag(1.0 / rcorr)
        # temperature
        self._B0[irT, iux] += 1j * kx * (gam - 1) * np.diag(P / rho)
        self._B0[irT, iur] += np.diag(dT + (gam - 1) * P / rho / rcorr)
        self._B0[irT, iut] += 1j * m * (gam - 1) * np.diag(P / rho / rcorr)
        # B1
        # self._B1 = np.diag(np.tile(q.u, self.nvar)) @ np.kron(np.eye(self.nvar), D)
        self._B1 = np.zeros((N, N))
        self._B1[irho, iur] = np.diag(rho) @ D
        self._B1[iur, irho] = np.diag(P / rho**2) @ D
        self._B1[iur, irT] = D
        self._B1[irT, iur] = np.diag((gam - 1) * P / rho) @ D
        #
        self._B = -self._B1 - self._B0
        self.compute_BC()

    def compute_BC(self):
        self.setBC_axis(self._basestate['m'])
        self.setBC_far()

    def _clear_row(self, irow):
        self._At[irow, :] = 0.0
        self._B[irow, :] = 0.0

    def setBC_axis(self, m):
        n = self.dim
        D = self._radial_matder(1)
        irho, iux, iur, iut, irT = (ivar * n for ivar in range(self.nvar))
        if m == 0:
            # Scalars are even; both transverse velocity components are odd.
            for irow, icol in ((irho, irho), (iux, iux), (irT, irT)):
                self._clear_row(irow)
                self._B[irow, icol : icol + n] = D[0, :]
            for irow in (iur, iut):
                self._clear_row(irow)
                self._B[irow, irow] = 1.0
        elif abs(m) == 1:
            # Scalars vanish, while regular Cartesian transverse velocity
            # requires utheta - i*sign(m)*ur = 0 and d(utheta + i*sign(m)*ur)/dr = 0.
            for irow in (irho, iux, irT):
                self._clear_row(irow)
                self._B[irow, irow] = 1.0
            sign_m = np.sign(m)
            self._clear_row(iur)
            self._B[iur, iur] = -1j * sign_m
            self._B[iur, iut] = 1.0
            self._clear_row(iut)
            self._B[iut, iur : iur + n] = 1j * sign_m * D[0, :]
            self._B[iut, iut : iut + n] = D[0, :]
        else:  # m >= 2
            # All perturbation components vanish as r**(|m|-1) or faster.
            for irow in (irho, iux, iur, iut, irT):
                self._clear_row(irow)
                self._B[irow, irow] = 1.0

    def setBC_far(self):
        n = self.dim
        for ivar in range(self.nvar):
            irow = (ivar + 1) * n - 1
            self._clear_row(irow)
            self._B[irow, irow] = 1.0


NSCYL_VARIABLES = ('rho', 'ux', 'ur', 'utheta', 'rt')


class NScyl(LinOperator):
    """Inviscid compressible biglobal stability on an annular sector.

    Perturbations vary as exp(i*kx*x - i*omega*t), with five primitive
    variables (rho, ux, ur, utheta, RT). The base flow has axial velocity Ux,
    density rho, and uniform pressure P; Ux and rho may vary in r and theta.
    The upper theta endpoint is excluded. ``bloch_phase`` imposes
    q(theta+delta_theta)=exp(1j*bloch_phase)q(theta); the base flow remains periodic.
    By default, at rmin density and RT perturbations satisfy zero radial derivative;
    radial and azimuthal velocity perturbations vanish. Axial velocity uses
    homogeneous Dirichlet by default; ``ux_inner_bc='neumann'`` imposes its
    zero radial derivative instead. All perturbations vanish at rmax.
    Zero derivatives of density and RT imply zero pressure derivative only
    where the base density and RT also have zero radial derivatives.
    ``inner_bc`` and ``outer_bc`` can instead specify a mapping for each of
    rho, ux, ur, utheta and rt to homogeneous 'dirichlet' or 'neumann'.
    When a mapping is supplied, omitted variables default to Dirichlet, and
    its ux entry takes precedence over ``ux_inner_bc``. Without an inner
    mapping the original inner conditions and ``ux_inner_bc`` are preserved;
    without an outer mapping all variables use Dirichlet. Neumann conditions
    constrain the auxiliary radial derivative. Pressure is reconstructed from
    rho and RT rather than imposed independently.
    rmin must be positive; this option does not impose full axis regularity.
    ``radial_mapping`` optionally maps uniform computational coordinates to a
    nonuniform physical radial grid via CompactFiniteDifference.

    Compact derivatives are retained as sparse algebraic constraints on
    auxiliary derivative variables, avoiding dense differentiation matrices.
    """

    def __init__(self, nr, ntheta, rmin, rmax, delta_theta=2*np.pi,
                 basestate=None, order=4, ux_inner_bc='dirichlet', radial_mapping=None,
                 inner_bc=None, outer_bc=None, bloch_phase=0.0):
        if rmin <= 0 or not np.isfinite(rmin):
            raise ValueError("NScyl requires finite rmin > 0")
        if not np.isfinite(delta_theta) or delta_theta <= 0:
            raise ValueError("delta_theta must be positive and finite")
        if not np.isfinite(bloch_phase):
            raise ValueError("bloch_phase must be finite")
        self.bloch_phase = float(bloch_phase)
        if ux_inner_bc not in ('dirichlet', 'neumann'):
            raise ValueError("ux_inner_bc must be 'dirichlet' or 'neumann'")
        self.ux_inner_bc = ux_inner_bc
        if inner_bc is None:
            inner_bc = {'rho': 'neumann', 'rt': 'neumann', 'ux': ux_inner_bc}
        self.inner_bc = self._normalize_boundary_conditions(inner_bc)
        self.outer_bc = self._normalize_boundary_conditions(outer_bc)
        self.radial = CompactFiniteDifference(nr, rmin, rmax, order=order, mapping=radial_mapping)
        self.angular = CompactFiniteDifference(ntheta, 0, delta_theta, periodic=True, order=order)
        self.nr, self.ntheta = self.radial.npts, self.angular.npts
        self.nvar = 5
        self._basestate = None
        self._B = None
        if basestate is not None:
            self.set_basestate(basestate)

    @staticmethod
    def _normalize_boundary_conditions(spec):
        if spec is None:
            spec = {}
        if not isinstance(spec, Mapping):
            raise TypeError("boundary conditions must be a mapping")
        unknown = set(spec) - set(NSCYL_VARIABLES)
        if unknown:
            raise ValueError("unknown boundary variables: {}".format(sorted(unknown)))
        result = {name: spec.get(name, 'dirichlet') for name in NSCYL_VARIABLES}
        if any(kind not in ('dirichlet', 'neumann') for kind in result.values()):
            raise ValueError("boundary conditions must be 'dirichlet' or 'neumann'")
        return result

    @property
    def dim(self):
        return self.nr * self.ntheta

    @property
    def r(self):
        return self.radial.x

    @property
    def theta(self):
        return self.angular.x

    @property
    def x(self):
        return self.r

    def set_basestate(self, state):
        required = ("kx", "rho", "P", "Ux", "gamma")
        missing = [key for key in required if key not in state]
        if missing:
            raise ValueError("missing base-state keys: " + ", ".join(missing))
        shape = (self.nr, self.ntheta)
        fields = {}
        for key in ("rho", "P", "Ux"):
            value = np.asarray(state[key], dtype=float)
            if value.shape == (self.nr,):
                value = value[:, None]
            try:
                fields[key] = np.broadcast_to(value, shape).copy()
            except ValueError:
                raise ValueError("{} must be scalar, radial, or shape {}".format(key, shape))
            if not np.all(np.isfinite(fields[key])):
                raise ValueError("base-state fields must be finite")
        if np.any(fields['rho'] <= 0) or np.any(fields['P'] <= 0):
            raise ValueError("rho and P must be positive")
        if not np.allclose(fields['P'], fields['P'].flat[0], rtol=1e-12, atol=0):
            raise ValueError("an axial inviscid base flow requires uniform pressure")
        if not np.isfinite(state['kx']) or not np.isfinite(state['gamma']) or state['gamma'] <= 1:
            raise ValueError("kx must be finite and gamma must be finite and > 1")
        self._basestate = dict(state, **fields)
        self._B = None

    def compute_operators(self):
        if self._basestate is None:
            raise ValueError("set a base state before computing operators")
        n, nt = self.dim, self.ntheta
        ar, br = self.radial.matrices(1)
        at, bt = self.angular.matrices(1)
        Ar = sp.kron(ar, sp.eye(nt), format='csc')
        Br = sp.kron(br, sp.eye(nt), format='csc')
        At = sp.kron(sp.eye(self.nr), at, format='csc')
        Bt = sp.kron(sp.eye(self.nr), bt, format='csc')
        r = np.repeat(self.r, nt)
        rho, P, U = (self._basestate[key].ravel() for key in ('rho', 'P', 'Ux'))
        k, gamma = self._basestate['kx'], self._basestate['gamma']
        T = P / rho
        Dr = lambda v: spla.spsolve(Ar, Br @ v)
        Dt = lambda v: spla.spsolve(At, Bt @ v)
        diag = lambda v: sp.diags(v, format='csr', dtype=complex)
        blocks = [[sp.csr_matrix((n, n), dtype=complex) for _ in range(5)] for _ in range(5)]
        radial = [[sp.csr_matrix((n, n), dtype=complex) for _ in range(5)] for _ in range(5)]
        angular = [[sp.csr_matrix((n, n), dtype=complex) for _ in range(5)] for _ in range(5)]
        for j in range(5):
            blocks[j][j] += 1j*k*diag(U)
        blocks[0][1] += 1j*k*diag(rho)
        blocks[0][2] += diag(Dr(rho) + rho/r)
        radial[0][2] += diag(rho)
        blocks[0][3] += diag(Dt(rho)/r)
        angular[0][3] += diag(rho/r)
        blocks[1][0] += 1j*k*diag(T/rho)
        blocks[1][2] += diag(Dr(U))
        blocks[1][3] += diag(Dt(U)/r)
        blocks[1][4] += 1j*k*sp.eye(n, format='csr')
        blocks[2][0] += diag(Dr(T)/rho)
        radial[2][0] += diag(T/rho)
        blocks[2][4] += diag(Dr(rho)/rho)
        radial[2][4] += sp.eye(n, format='csr')
        blocks[3][0] += diag(Dt(T)/(rho*r))
        angular[3][0] += diag(T/(rho*r))
        blocks[3][4] += diag(Dt(rho)/(rho*r))
        angular[3][4] += diag(1/r)
        blocks[4][1] += 1j*k*diag((gamma-1)*T)
        blocks[4][2] += diag(Dr(T) + (gamma-1)*T/r)
        radial[4][2] += diag((gamma-1)*T)
        blocks[4][3] += diag(Dt(T)/r)
        angular[4][3] += diag((gamma-1)*T/r)
        L = (-sp.hstack((sp.bmat(blocks), sp.bmat(radial), sp.bmat(angular)), format='csr')).tolil()
        mass = sp.eye(5*n, 15*n, format='lil', dtype=complex)
        boundary = np.r_[np.arange(nt), np.arange((self.nr-1)*nt, n)]
        for variable in range(5):
            rows = variable*n + boundary
            L[rows, :] = 0
            mass[rows, :] = 0
            L[rows, rows] = 1
        # Auxiliary variables are ordered [q, dq/dr, dq/dtheta].
        for offset, bc in ((0, self.inner_bc), (n-nt, self.outer_bc)):
            for variable, name in enumerate(NSCYL_VARIABLES):
                if bc[name] == 'neumann':
                    points = offset + np.arange(nt)
                    rows = variable*n + points
                    L[rows, rows] = 0
                    L[rows, (5 + variable)*n + points] = 1
        zero = sp.csr_matrix((5*n, 5*n))
        Ar5, Br5 = sp.kron(sp.eye(5), Ar), sp.kron(sp.eye(5), Br)
        at_mode, bt_mode = self.angular.bloch_matrices(1, self.bloch_phase)
        At_mode = sp.kron(sp.eye(self.nr), at_mode, format='csc')
        Bt_mode = sp.kron(sp.eye(self.nr), bt_mode, format='csc')
        At5, Bt5 = sp.kron(sp.eye(5), At_mode), sp.kron(sp.eye(5), Bt_mode)
        self._B = sp.vstack((L, sp.hstack((Br5, -Ar5, zero)),
                             sp.hstack((Bt5, zero, -At5))), format='csc')
        self._B.eliminate_zeros()
        self._At = sp.vstack((mass, sp.csr_matrix((10*n, 15*n))), format='csc')

    def solve_eig(self, nev=12, sigma=0.5+0.1j, tol=1e-9, maxiter=None, progress=None):
        """Find eigenvalues near sigma; optionally report progress through a callback."""
        if self._B is None:
            self.compute_operators()
        K = 1j*self._B
        if progress is not None:
            progress('Factorizing shifted matrix {} (sigma={})'.format(K.shape, sigma))
        start = perf_counter()
        lu = spla.splu((K - sigma*self._At).tocsc())
        if progress is not None:
            progress('LU factorization completed in {:.2f}s; starting Arnoldi (nev={})'.format(perf_counter()-start, nev))
        start = perf_counter()
        solves = 0

        def apply_shift_invert(v):
            nonlocal solves
            result = lu.solve(self._At @ v)
            solves += 1
            if progress is not None and solves % 50 == 0:
                progress('Arnoldi: {} shifted solves in {:.2f}s'.format(solves, perf_counter()-start))
            return result

        op = spla.LinearOperator(K.shape, matvec=apply_shift_invert, dtype=complex)
        mu, vectors = spla.eigs(op, k=nev, which='LM', tol=tol, maxiter=maxiter)
        if progress is not None:
            progress('Arnoldi completed: {} shifted solves in {:.2f}s'.format(solves, perf_counter()-start))
        self._vals = sigma + 1/mu
        self._vects = vectors
        return self._vals, self._vects


# ===============================================================
# automatic testing

if __name__ == "__main__":
    import doctest

    doctest.testmod()
