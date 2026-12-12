import aerokit.stability as stab
import numpy as np
import pytest
import scipy.sparse as sp


def test_base_initdefault():
    SpOp = stab.LinOperator()
    assert SpOp.x[0] == -1.0
    assert SpOp.x[-1] == 1.0
    assert SpOp.dim == 100
    assert SpOp._basestate is None


def test_base_init():
    n = 20
    u = 100.0
    SpOp = stab.LinOperator(n, 0, 10.0)
    assert SpOp.dim == n
    assert SpOp.x[0] == 0.0
    assert SpOp.x[-1] == 10.0
    SpOp.set_basestate(u)
    SpOp.check_basestate()


class Test_mat33:
    def init(self) -> None:
        n = 3
        self.Op = stab.LinOperator(n)
        # should be defined by a class "compute_operators"
        self.Op._B = np.array([1, 2, 3, 1, 2, 1, 3, 2, 1]).reshape((n, n))
        self.Op._At = np.eye(n) / self.Op._harmonic_time_coef

    def test_eig(self):
        self.init()
        B, _ = self.Op.get_RHS_time_matrices()  # check only RHS
        vals, _ = np.linalg.eig(B)
        assert np.max(np.abs(vals)) == pytest.approx(3 + np.sqrt(5))

    def test_rayleigh(self):
        self.init()
        vpmax, _ = self.Op.converge_eigenpair(200.0, [1.0, 1.0, 1.0])
        assert vpmax == pytest.approx(3 + np.sqrt(5))


def test_rayleigh_exact_eigenpair_exits_on_singular_correction():
    """An exact eigenpair makes the Rayleigh correction matrix singular."""
    operator = stab.LinOperator(2)
    omega_exact = 3.0
    operator._At = np.eye(2)
    operator._B = -1j * omega_exact * operator._At
    initial_mode = np.array([3.0, 4.0])

    omega, mode = operator.converge_eigenpair(omega_exact, initial_mode)

    assert omega == omega_exact
    assert np.allclose(mode, initial_mode / np.linalg.norm(initial_mode))


@pytest.mark.parametrize("sparse", [False, True])
def test_rayleigh_generalized_singular_mass(sparse):
    operator = stab.LinOperator(3)
    k = np.array([[1.1 + 0.1j, 0.5, 0], [0, 2, 0], [-1, -1, 1]])
    mass = np.diag([1.0, 1.0, 0.0])
    if sparse:
        k, mass = sp.csc_matrix(k), sp.csc_matrix(mass)
    operator._B = k
    operator._At = mass / operator._harmonic_time_coef
    omega, vector, iterations, residual = operator.converge_eigenpair(
        1 + 0.1j, [1, 0.01, 1.01], niter=20, tol=1e-11, strict=True, return_info=True
    )
    assert omega == pytest.approx(1.1 + 0.1j, abs=1e-10)
    assert iterations > 0 and residual < 1e-11
    assert np.linalg.norm(k @ vector - omega * (mass @ vector)) < 1e-10


def test_rayleigh_uses_injected_linear_solver():
    operator = stab.LinOperator(2)
    operator._B = np.diag([1.0, 2.0])
    operator._At = np.eye(2) / operator._harmonic_time_coef
    calls = []

    def solver(matrix, rhs):
        calls.append(1)
        return np.linalg.solve(matrix, rhs)

    omega, _, count, residual = operator.converge_eigenpair(
        1.1, [1, 0.1], niter=20, strict=True, return_info=True, linear_solve=solver
    )
    assert omega == pytest.approx(1.0)
    assert count == len(calls) > 0 and residual < 1e-9
