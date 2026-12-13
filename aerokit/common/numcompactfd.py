"""Compact finite differences on uniform or smoothly mapped grids."""
import math

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.optimize import brentq


class ClusteredMapping:
    """Smooth monotone map xi in [0, 1] to [xmin, xmax], clustered at center.

    The computational coordinate is proportional to r + strength*width*
    arctan((r-center)/width). strength=0 gives a uniform physical grid.
    """

    def __init__(self, xmin, xmax, center=1.0, width=0.5, strength=2.0):
        if not np.all(np.isfinite([xmin, xmax, center, width, strength])) or not xmin < center < xmax or width <= 0 or strength < 0:
            raise ValueError('require finite xmin < center < xmax, width > 0 and strength >= 0')
        self.xmin, self.xmax, self.center = xmin, xmax, center
        self.width, self.strength = width, strength
        self._lo = self._F(xmin)
        self._span = self._F(xmax) - self._lo

    def _F(self, x):
        return x + self.strength*self.width*np.arctan((x-self.center)/self.width)

    def xi_to_x(self, xi):
        xi = np.asarray(xi, dtype=float)
        if np.any((xi < 0) | (xi > 1)):
            raise ValueError('xi must lie in [0, 1]')
        def inverse(t):
            if t == 0:
                return self.xmin
            if t == 1:
                return self.xmax
            return brentq(lambda x: self._F(x) - self._lo - t*self._span, self.xmin, self.xmax)
        return np.array([inverse(t) for t in xi.flat]).reshape(xi.shape)

    def dx_dxi(self, xi):
        x = self.xi_to_x(xi)
        z = (x-self.center)/self.width
        return self._span/(1 + self.strength/(1 + z*z))

    def d2x_dxi2(self, xi):
        x = self.xi_to_x(xi)
        z = (x-self.center)/self.width
        slope = 1 + self.strength/(1 + z*z)
        fsecond = -2*self.strength*z/(self.width*(1+z*z)**2)
        return -self._span**2*fsecond/slope**3


class CompactFiniteDifference:
    """Fourth- or sixth-order compact first and second derivatives.

    ``matrices(m)`` returns sparse CSC matrices A, B satisfying A u^(m) = B u.
    ``matder(m)`` returns the dense matrix D = solve(A, B). Nonperiodic
    boundary rows use explicit one-sided formulas of the requested order.
    Periodic grids omit the right endpoint. With a mapping, ``h`` is the
    computational spacing in xi; mapped second derivatives require the
    coupled ``second_derivative_constraints`` relation.
    """

    def __init__(self, npts, xmin=-1.0, xmax=1.0, periodic=False, order=4, mapping=None):
        if order not in (4, 6):
            raise ValueError("order must be 4 or 6")
        if int(npts) != npts or npts < order + 2:
            raise ValueError("npts must be an integer at least order + 2")
        if not np.isfinite(xmin) or not np.isfinite(xmax) or xmax <= xmin:
            raise ValueError("xmin and xmax must be finite and increasing")
        self.npts = int(npts)
        self.periodic = bool(periodic)
        self.order = order
        if mapping is not None and periodic:
            raise ValueError('mapped periodic grids are not supported')
        self.mapping = mapping
        if mapping is None:
            self.h = (xmax - xmin) / (self.npts if self.periodic else self.npts - 1)
            self.x = np.linspace(xmin, xmax, self.npts, endpoint=not self.periodic)
        else:
            self.h = 1.0/(self.npts-1)
            self.xi = np.linspace(0., 1., self.npts)
            self.x = np.asarray(mapping.xi_to_x(self.xi))
            self._J = np.asarray(mapping.dx_dxi(self.xi))
            self._Jprime = np.asarray(mapping.d2x_dxi2(self.xi))
            if self.x.shape != self.xi.shape or self._J.shape != self.xi.shape or self._Jprime.shape != self.xi.shape or not np.all(np.isfinite(self.x)) or not np.all(np.isfinite(self._J)) or not np.all(np.isfinite(self._Jprime)) or np.any(self._J <= 0) or np.any(np.diff(self.x) <= 0) or not np.allclose([self.x[0], self.x[-1]], [xmin, xmax]):
                raise ValueError('mapping must be finite, increasing, and match the grid endpoints')

    def matrices(self, derivative=1):
        """Return independent sparse matrices for the requested derivative."""
        if self.mapping is not None and derivative == 2:
            raise ValueError('mapped second derivative requires second_derivative_constraints()')
        A, B = self._computational_matrices(derivative)
        if self.mapping is not None:
            A = A @ sp.diags(self._J, format='csc')
        return A.tocsc(), B

    def bloch_matrices(self, derivative=1, phase=0.0):
        """Periodic compact constraints with u(x+L)=exp(i*phase)u(x)."""
        if not self.periodic:
            raise ValueError('Bloch phase requires a periodic grid')
        if not np.isfinite(phase):
            raise ValueError('Bloch phase must be finite')
        A, B = self.matrices(derivative)
        if phase == 0:
            return A, B
        def wrap(matrix):
            matrix = matrix.tocoo().astype(complex)
            diff = matrix.col - matrix.row
            matrix.data[diff < -(self.npts // 2)] *= np.exp(1j * phase)
            matrix.data[diff > self.npts // 2] *= np.exp(-1j * phase)
            return matrix.tocsc()
        return wrap(A), wrap(B)

    def _computational_matrices(self, derivative):
        if derivative not in (1, 2):
            raise ValueError("derivative must be 1 or 2")
        n, h = self.npts, self.h
        A = sp.lil_matrix((n, n))
        B = sp.lil_matrix((n, n))
        radius = 1 if self.order == 4 else 2
        if derivative == 1:
            alpha = 1/4 if self.order == 4 else 1/3
            coeff = {-1: -3/4, 1: 3/4} if self.order == 4 else {-2: -1/36, -1: -7/9, 1: 7/9, 2: 1/36}
        else:
            alpha = 1/10 if self.order == 4 else 2/11
            coeff = {-1: 6/5, 0: -12/5, 1: 6/5} if self.order == 4 else {-2: 3/44, -1: 12/11, 0: -51/22, 1: 12/11, 2: 3/44}
        for i in range(n):
            if not self.periodic and (i < radius or i >= n - radius):
                # Solve moment equations in grid units, then scale by h.
                size = self.order + derivative
                start = min(max(i - size // 2, 0), n - size)
                offsets = np.arange(start, start + size) - i
                moments = np.array([offsets.astype(float)**k for k in range(size)])
                rhs = np.zeros(size)
                rhs[derivative] = math.factorial(derivative)
                A[i, i] = 1.0
                B[i, start:start + size] = la.solve(moments, rhs) / h**derivative
            else:
                A[i, i] = 1.0
                A[i, (i - 1) % n] = alpha
                A[i, (i + 1) % n] = alpha
                for offset, value in coeff.items():
                    B[i, (i + offset) % n] = value / h**derivative
        return A.tocsc(), B.tocsc()

    def second_derivative_constraints(self):
        """Return sparse C, B, E such that C u_xx = B u - E u_x."""
        A, B = self._computational_matrices(2)
        if self.mapping is None:
            return A, B, sp.csc_matrix(A.shape)
        return (A @ sp.diags(self._J**2, format='csc'), B,
                A @ sp.diags(self._Jprime, format='csc'))

    def matder(self, derivative=1):
        """Return the dense differentiation matrix for derivative 1 or 2."""
        if derivative == 2 and self.mapping is not None:
            C, B, E = self.second_derivative_constraints()
            return la.solve(C.toarray(), B.toarray() - E @ self.matder(1))
        A, B = self.matrices(derivative)
        return la.solve(A.toarray(), B.toarray())
