import numpy as np
import scipy.linalg as scilin
import aerokit.common.numspectral as ns
from aerokit.stability.eigen import rayleigh_iteration
from typing import Any


class LinOperator:
    # this definition is related to arbitratry definition of omega: q(t) ~ exp(-j * omega * t)
    _harmonic_time_coef = -1j
    _BC_dict = {}

    def __init__(self, n=100, xmin=None, xmax=None, diffop=None) -> None:
        self._diffop = ns.ChebCollocation(n, xmin, xmax) if diffop is None else diffop
        self._basestate = None
        self._B = None
        self._BC_type = None

    @property
    def dim(self):
        return self._diffop.npts

    @property
    def x(self):
        return self._diffop.x

    def set_basestate(self, state: Any):
        """set base state as it will be used by derived class"""
        self._basestate = state

    def _check_BC(self, bc: Any):
        """BC should be a dict with at least a 'type' key"""
        xbc = {"type": bc} if isinstance(bc, str) else bc
        if xbc["type"] not in self._BC_dict.keys():
            raise ValueError(f"{xbc['type']} key not found in available BC keys: {self._BC_dict.keys()}")
        return xbc

    def set_BC(self, Ltype: Any, Rtype: Any):
        self._BC_type = [self._check_BC(Ltype), self._check_BC(Rtype)]

    def check_basestate(self):
        return self._basestate is not None

    def compute_operators(self):
        raise NotImplementedError("this class must be overcharged and operators defined")

    def compute_BC(self):
        pass

    def get_RHS_time_matrices(self):
        if self._B is None:
            self.compute_operators()
        return self._B, self._At

    def solve_eig(self, finite_only=False, beta_rtol=1.0e-8):
        """
        Solve the generalized eigenvalue problem.

        Set ``finite_only`` to discard infinite eigenvalues introduced by
        algebraic boundary conditions.
        """
        B, Id = self.get_RHS_time_matrices()
        if finite_only:
            alpha_beta, vects = scilin.eig(B, self._harmonic_time_coef * Id, homogeneous_eigvals=True)
            alpha, beta = alpha_beta
            finite = np.abs(beta) > beta_rtol * np.max(np.abs(beta))
            self._vals = alpha[finite] / beta[finite]
            self._vects = vects[:, finite]
        else:
            self._vals, self._vects = scilin.eig(B, self._harmonic_time_coef * Id)
        return self._vals, self._vects

    def select_and_sort(self, realmin=0.0, realmax=1.0e99, imagmin=-1e10, imagmax=1e10, sort="real", verbose=True):
        """select and sort"""
        vp = self._vals
        condition = (vp.real < realmax) & (vp.real >= realmin) & (vp.imag > imagmin) & (vp.imag < imagmax)
        vals = np.compress(condition, self._vals)
        vects = np.compress(condition, self._vects, axis=1)
        np.set_printoptions(formatter={"float_kind": "{:.4f}".format})
        if verbose:
            print(f"{vals.size}/{vp.size} remaining eigenvalues")
        sortmethod = {
            "real": np.real,
            "imag": lambda x: -np.imag(x),
        }
        order = np.argsort(sortmethod[sort](vals))
        return vals, vects, order

    def converge_eigenpair(self, omega, eigenmode, niter=10, *, tol=1e-9, strict=False, return_info=False, linear_solve=None):
        """Refine an eigenpair of the operator's generalized pencil.

        The original two-value return remains the default. Set return_info to
        receive (omega, eigenmode, iteration_count, relative_residual); strict
        raises if the requested residual is not met within niter iterations.
        Dense and sparse pencils and singular mass matrices are supported.
        """
        B, M = self.get_RHS_time_matrices()
        result = rayleigh_iteration(B, self._harmonic_time_coef * M, omega, eigenmode,
                                    tol=tol, maxiter=niter, strict=strict,
                                    linear_solve=linear_solve)
        return result if return_info else result[:2]


# ===============================================================
# automatic testing

if __name__ == "__main__":
    import doctest

    doctest.testmod()
