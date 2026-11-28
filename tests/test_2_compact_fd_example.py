"""Compare compact FD solves. Run pytest with -s to display timings.

Times include operator construction and solution, excluding common matrix
assembly and condition-number calculation. Condition numbers use the 2-norm.
"""
from time import process_time

import numpy as np
import pytest
import scipy.linalg as la
import scipy.sparse.linalg as spla
from aerokit.common.numcompactfd import CompactFiniteDifference, ClusteredMapping


@pytest.mark.parametrize("n", [51, 101, 201, 401])
def test_compact_solve_matches_dense_operator(n):
    grid = CompactFiniteDifference(n, 0.0, 1.0)
    A, B = grid.matrices(1)
    A, B = A.tolil(), B.tolil()
    # Replace the first equation by the boundary condition u(0) = f[0].
    A[0, :] = 0.0
    B[0, :] = 0.0
    A[0, 0] = B[0, 0] = 1.0
    A, B = A.tocsc(), B.tocsc()

    x = np.linspace(0.0, 1.0, n)
    exact = np.sin(2 * np.pi * x) + 0.25 * np.cos(4 * np.pi * x)
    f = 2 * np.pi * np.cos(2 * np.pi * x) - np.pi * np.sin(4 * np.pi * x)
    original_A, _ = grid.matrices(1)
    rhs = original_A @ f
    rhs[0] = exact[0]

    dense_times, compact_times = [], []
    for _ in range(3):
        start = process_time()
        D = la.solve(A.toarray(), B.toarray())
        dense = la.solve(D, la.solve(A.toarray(), rhs))
        dense_times.append(process_time() - start)
        start = process_time()
        compact = spla.spsolve(B, rhs)
        compact_times.append(process_time() - start)

    print("\nN={} dense CPU={:.3e}s compact CPU={:.3e}s cond(D)={:.3e} cond(B)={:.3e} "
          "difference={:.3e} error={:.3e}".format(
              n, min(dense_times), min(compact_times), np.linalg.cond(D),
              np.linalg.cond(B.toarray()), np.linalg.norm(dense - compact, np.inf),
              np.linalg.norm(dense - exact, np.inf)))
    np.testing.assert_allclose(dense, compact, rtol=1e-10, atol=1e-10)
    assert np.linalg.norm(compact - exact, np.inf) < 2e-5


@pytest.mark.parametrize("order", [4, 6])
@pytest.mark.parametrize("periodic", [False, True])
@pytest.mark.parametrize("derivative", [1, 2])
def test_derivative_accuracy(order, periodic, derivative):
    errors = []
    for n in (32, 64):
        grid = CompactFiniteDifference(n, 0, 2 * np.pi, periodic=periodic, order=order)
        A, B = grid.matrices(derivative)
        u = np.sin(grid.x)
        exact = np.cos(grid.x) if derivative == 1 else -u
        result = spla.spsolve(A, B @ u)
        np.testing.assert_allclose(grid.matder(derivative) @ u, result, atol=1e-10)
        errors.append(np.max(np.abs(result - exact)))
    assert errors[1] < errors[0] / (2 ** (order - 1))


@pytest.mark.parametrize('order', [4, 6])
@pytest.mark.parametrize('derivative', [1, 2])
def test_mapped_derivative_accuracy(order, derivative):
    errors = []
    mapping = ClusteredMapping(0., 4., center=1., width=0.7, strength=1.)
    for n in (65, 129):
        grid = CompactFiniteDifference(n, 0., 4., order=order, mapping=mapping)
        u = np.sin(grid.x)
        expected = np.cos(grid.x) if derivative == 1 else -u
        if derivative == 1:
            A, B = grid.matrices(1)
            actual = spla.spsolve(A, B @ u)
        else:
            C, B, E = grid.second_derivative_constraints()
            A1, B1 = grid.matrices(1)
            first = spla.spsolve(A1, B1 @ u)
            actual = spla.spsolve(C, B @ u - E @ first)
        np.testing.assert_allclose(grid.matder(derivative) @ u, actual, atol=1e-10)
        errors.append(np.max(abs(actual-expected)))
    assert errors[1] < errors[0] / (2**(order-1))


def test_mapped_grid_endpoints_and_clustering():
    mapping = ClusteredMapping(0., 10., center=1., width=0.5, strength=2.)
    grid = CompactFiniteDifference(101, 0., 10., mapping=mapping)
    assert grid.x[0] == 0 and grid.x[-1] == 10
    assert np.all(np.diff(grid.x) > 0)
    assert np.min(np.diff(grid.x)[grid.x[:-1] < 2]) < np.max(np.diff(grid.x)[grid.x[:-1] > 5])
    with pytest.raises(ValueError, match='second derivative'):
        grid.matrices(2)
