"""Compact finite differences on a uniform one-dimensional grid."""
import math

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp


class CompactFiniteDifference:
    """Fourth- or sixth-order compact first and second derivatives.

    ``matrices(m)`` returns sparse CSC matrices A, B satisfying A u^(m) = B u.
    ``matder(m)`` returns the dense matrix D = solve(A, B). Nonperiodic
    boundary rows use explicit one-sided formulas of the requested order.
    Periodic grids omit the right endpoint.
    """

    def __init__(self, npts, xmin=-1.0, xmax=1.0, periodic=False, order=4):
        if order not in (4, 6):
            raise ValueError("order must be 4 or 6")
        if int(npts) != npts or npts < order + 2:
            raise ValueError("npts must be an integer at least order + 2")
        if not np.isfinite(xmin) or not np.isfinite(xmax) or xmax <= xmin:
            raise ValueError("xmin and xmax must be finite and increasing")
        self.npts = int(npts)
        self.periodic = bool(periodic)
        self.order = order
        self.h = (xmax - xmin) / (self.npts if self.periodic else self.npts - 1)
        self.x = np.linspace(xmin, xmax, self.npts, endpoint=not self.periodic)

    def matrices(self, derivative=1):
        """Return independent sparse matrices for the requested derivative."""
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

    def matder(self, derivative=1):
        """Return the dense differentiation matrix for derivative 1 or 2."""
        A, B = self.matrices(derivative)
        return la.solve(A.toarray(), B.toarray())
