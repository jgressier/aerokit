"""Eigenpair refinement for dense and sparse generalized eigenproblems."""

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.sparse.linalg import splu


def rayleigh_iteration(
    k, mass, omega, vector, tol=1e-9, maxiter=20, strict=True, linear_solve=None
):
    """Refine K x = omega M x, including pencils with singular M.

    Each inverse step solves (K - omega M)y = Mx. The updated omega
    minimizes the Euclidean residual ||Kx - omega Mx||. The return value is
    (omega, normalized x, iterations, relative residual). If strict is false,
    return the best available pair when the iteration limit is reached.
    An optional linear_solve(shifted_matrix, rhs) callback returns the full
    solution vector; without it SciPy selects dense or sparse direct LU.
    """
    if not np.isfinite(tol) or tol <= 0 or maxiter < 0:
        raise ValueError("tol must be positive and maxiter non-negative")
    x = np.asarray(vector, dtype=complex).copy()
    norm = np.linalg.norm(x)
    if not np.isfinite(norm) or norm == 0 or not np.isfinite(omega):
        raise ValueError("initial eigenpair must be finite and nonzero")
    x /= norm
    omega = complex(omega)
    for iteration in range(maxiter + 1):
        kx, mx = k @ x, mass @ x
        denominator = np.linalg.norm(kx) + abs(omega) * np.linalg.norm(mx)
        residual = (
            np.linalg.norm(kx - omega * mx) / denominator
            if denominator
            else (0.0 if np.linalg.norm(mx) else np.inf)
        )
        if residual <= tol or (iteration == maxiter and not strict):
            return omega, x, iteration, float(residual)
        if iteration == maxiter:
            break
        shifted = k - omega * mass
        try:
            if linear_solve is not None:
                y = np.asarray(linear_solve(shifted, mx), dtype=complex)
            else:
                y = (
                    splu(shifted.tocsc()).solve(mx)
                    if sp.issparse(shifted)
                    else la.solve(shifted, mx)
                )
        except (RuntimeError, la.LinAlgError) as exc:
            raise RuntimeError(
                f"Rayleigh iteration factorization failed at iteration {iteration}"
            ) from exc
        if y.shape != x.shape:
            raise ValueError("linear solver returned a vector with the wrong shape")
        norm = np.linalg.norm(y)
        if not np.isfinite(norm) or norm == 0:
            raise RuntimeError("Rayleigh iteration produced a zero or nonfinite vector")
        x = y / norm
        kx, mx = k @ x, mass @ x
        mm = np.vdot(mx, mx)
        if abs(mm) == 0:
            raise RuntimeError("Rayleigh quotient undefined: mass times vector is zero")
        omega = np.vdot(mx, kx) / mm
    raise RuntimeError(
        f"Rayleigh iteration did not converge in {maxiter} steps "
        f"(residual={residual:.3g})"
    )
