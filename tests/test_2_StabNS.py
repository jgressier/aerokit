import numpy as np

from aerokit.common.mapping import SemiInfiniteAlgebraicMapping
from aerokit.stability.NS import NSaxi, NScyl


def test_nsaxi_semi_infinite_mapping():
    operator = NSaxi(20, basestate=None, mapping=SemiInfiniteAlgebraicMapping(10.0))
    assert operator.r[0] == 0.0
    assert np.isinf(operator.r[-1])
    assert np.all(np.isfinite(operator._radial_matder(1)))


def test_nsaxi_default_basestate_is_none_and_not_shared():
    left = NSaxi(8)
    right = NSaxi(8)
    assert left._basestate is None
    assert right._basestate is None


def _operator_with_axis_bc(m):
    n = 10
    state = {
        "kx": 1.0,
        "m": m,
        "rho": np.ones(n),
        "P": np.ones(n),
        "Ux": np.zeros(n),
        "gamma": 1.4,
    }
    operator = NSaxi(n, rmin=0.0, rmax=1.0, basestate=state)
    operator.compute_operators()
    return operator


def test_nsaxi_requires_axis_on_radial_grid():
    n = 10
    state = {
        "kx": 1.0,
        "m": 0,
        "rho": np.ones(n),
        "P": np.ones(n),
        "Ux": np.zeros(n),
        "gamma": 1.4,
    }
    operator = NSaxi(n, rmin=0.1, rmax=1.0, basestate=state)

    with np.testing.assert_raises_regex(ValueError, "start at the axis"):
        operator.compute_operators()


def test_nsaxi_axis_bc_m0():
    operator = _operator_with_axis_bc(0)
    n = operator.dim
    D = operator._radial_matder(1)

    assert np.allclose(operator._B[0, :n], D[0, :])
    assert np.allclose(operator._B[n, n : 2 * n], D[0, :])
    assert operator._B[2 * n, 2 * n] == 1.0
    assert operator._B[3 * n, 3 * n] == 1.0
    assert np.allclose(operator._B[4 * n, 4 * n :], D[0, :])


def test_nsaxi_axis_bc_m1():
    operator = _operator_with_axis_bc(1)
    n = operator.dim
    D = operator._radial_matder(1)

    assert operator._B[0, 0] == 1.0
    assert operator._B[n, n] == 1.0
    assert operator._B[4 * n, 4 * n] == 1.0
    assert operator._B[2 * n, 2 * n] == -1j
    assert operator._B[2 * n, 3 * n] == 1.0
    assert np.allclose(operator._B[3 * n, 2 * n : 3 * n], 1j * D[0, :])
    assert np.allclose(operator._B[3 * n, 3 * n : 4 * n], D[0, :])


def test_nsaxi_computes_baseflow_gradients_internally():
    n = 10
    rho = np.linspace(1.0, 2.0, n)
    ux = np.linspace(0.2, 0.8, n) ** 2
    state = {
        "kx": 1.0,
        "m": 0,
        "rho": rho,
        "P": np.ones(n),
        "Ux": ux,
        "gamma": 1.4,
    }
    operator = NSaxi(n, rmin=0.0, rmax=1.0, basestate=state)
    operator.compute_operators()

    derivative = operator._radial_matder(1)
    density_gradient = derivative @ rho
    velocity_gradient = derivative @ ux
    temperature_gradient = derivative @ (state["P"] / rho)
    corrected_radius = np.maximum(operator.r, operator.r[1] / 10.0)

    continuity_radial_block = operator._B0[:n, 2 * n : 3 * n]
    axial_radial_block = operator._B0[n : 2 * n, 2 * n : 3 * n]
    radial_density_block = operator._B0[2 * n : 3 * n, :n]
    radial_temperature_block = operator._B0[2 * n : 3 * n, 4 * n :]

    assert np.allclose(np.diag(continuity_radial_block), density_gradient + rho / corrected_radius)
    assert np.allclose(np.diag(axial_radial_block), velocity_gradient)
    assert np.allclose(np.diag(radial_density_block), temperature_gradient / rho)
    assert np.allclose(np.diag(radial_temperature_block), density_gradient / rho)


def test_nscyl_fourier_action_and_radial_boundaries():
    nr, nt = 12, 16
    op = NScyl(nr, nt, 0.2, 2.0, basestate={
        'rho': 1.0, 'P': 1.0, 'Ux': 0.0, 'kx': 0.0, 'gamma': 1.4})
    op.compute_operators()
    # Continuity for u_theta = r sin(theta) is -cos(theta).
    field = op.r[:, None] * np.sin(op.theta)[None, :]
    q = np.zeros(15*op.dim, dtype=complex)
    q[3*op.dim:4*op.dim] = field.ravel()
    A, B = op.angular.matrices(1)
    import scipy.sparse.linalg as spla
    derivative = np.array([spla.spsolve(A, B @ row) for row in field])
    q[13*op.dim:14*op.dim] = derivative.ravel()
    result = (op._B @ q)[:op.dim].reshape(nr, nt)
    np.testing.assert_allclose(result[1:-1], -np.cos(op.theta)[None, :] * np.ones((nr-2, 1)), atol=2e-4)
    assert op._At[:nt].nnz == 0
    assert op._At[op.dim-nt:op.dim].nnz == 0


def test_nscyl_invalid_base_and_grid():
    with np.testing.assert_raises(ValueError):
        NScyl(10, 10, 0, 1)
    op = NScyl(10, 10, 0.1, 1)
    with np.testing.assert_raises(ValueError):
        op.set_basestate(dict(kx=1, gamma=1.4, rho=1, Ux=0, P=np.linspace(1, 2, 10)))
    with np.testing.assert_raises_regex(ValueError, 'ux_inner_bc'):
        NScyl(10, 10, 0.1, 1, ux_inner_bc='invalid')


def test_nscyl_inner_axial_neumann_boundary():
    state = {'rho': 1., 'P': 1., 'Ux': 0., 'kx': 1., 'gamma': 1.4}
    op = NScyl(8, 8, 0.1, 1, basestate=state, ux_inner_bc='neumann')
    op.compute_operators()
    n, nt = op.dim, op.ntheta
    rows = n + np.arange(nt)
    # Boundary equation selects the auxiliary radial derivative, not u_x.
    matrix = op._B[rows, :].toarray()
    expected = np.zeros_like(matrix)
    expected[np.arange(nt), 6*n + np.arange(nt)] = 1
    np.testing.assert_array_equal(matrix, expected)
    assert op._At[rows].nnz == 0
    # A spatially constant axial perturbation satisfies both the inner
    # Neumann row and the compact radial derivative relation.
    q = np.zeros(15*n)
    q[n:2*n] = 1
    result = op._B @ q
    np.testing.assert_allclose(result[rows], 0, atol=1e-12)
    np.testing.assert_allclose(result[6*n:7*n], 0, atol=1e-12)
    # Its outer Dirichlet condition remains nonzero.
    np.testing.assert_allclose(result[2*n-nt:2*n], 1)


def test_nscyl_inner_density_and_temperature_neumann():
    state = {'rho': 1., 'P': 1., 'Ux': 0., 'kx': 1., 'gamma': 1.4}
    op = NScyl(8, 8, 0.1, 1, basestate=state)
    op.compute_operators()
    n, nt = op.dim, op.ntheta
    for variable in (0, 4):
        rows = variable*n + np.arange(nt)
        expected = np.zeros((nt, 15*n))
        expected[np.arange(nt), (5+variable)*n + np.arange(nt)] = 1
        np.testing.assert_array_equal(op._B[rows, :].toarray(), expected)
        assert op._At[rows].nnz == 0
        outer = variable*n + np.arange(n-nt, n)
        expected = np.zeros((nt, 15*n))
        expected[np.arange(nt), outer] = 1
        np.testing.assert_array_equal(op._B[outer, :].toarray(), expected)
    # Axial velocity still defaults to Dirichlet.
    assert op._B[n, n] == 1


def test_nscyl_sparse_eigenpair_residual():
    import scipy.sparse as sp
    op = NScyl(8, 8, 0.2, 2.0, basestate={
        'rho': 1.0, 'P': 1.0, 'Ux': 0.5, 'kx': 1.0, 'gamma': 1.4})
    values, vectors = op.solve_eig(nev=3, sigma=0.7+0.2j)
    assert sp.issparse(op._B) and sp.issparse(op._At)
    for omega, q in zip(values, vectors.T):
        bq, mq = op._B @ q, op._At @ q
        assert np.linalg.norm(1j*bq - omega*mq) < 1e-7*(np.linalg.norm(bq) + abs(omega)*np.linalg.norm(mq))


def test_jet_example_mach_and_shear_midpoint():
    from examples.stability.compare_nsaxi_nscyl import state

    for mach in (0.8, 1.5):
        jet = state(np.array([0.0, 1.0, 4.0]), mach=mach)
        assert jet['Ux'][1] == 0.5
        assert jet['Ux'][-1] < 1e-10
        np.testing.assert_allclose(jet['Ux'][0] / np.sqrt(jet['gamma'] * jet['P'][0] / jet['rho'][0]), mach)


def test_jet_validation_regular_and_clustered_grids():
    from examples.stability.jet_validation_common import setup_cyl

    regular = setup_cyl(32, 6, degrees=30, strength=0)
    clustered = setup_cyl(32, 6, degrees=30, strength=2)
    np.testing.assert_allclose(np.diff(regular.r), np.diff(regular.r)[0])
    assert np.ptp(np.diff(clustered.r)) > 0.01
    np.testing.assert_allclose(clustered.r[[0, -1]], regular.r[[0, -1]])


def test_nscyl_mapped_radial_derivative_constraint():
    from aerokit.common.numcompactfd import ClusteredMapping
    import scipy.sparse.linalg as spla

    nr, nt = 20, 6
    mapping = ClusteredMapping(0.1, 4., center=1., width=0.5, strength=2.)
    op = NScyl(nr, nt, 0.1, 4., radial_mapping=mapping,
               basestate={'rho': 1., 'P': 1., 'Ux': 0., 'kx': 1., 'gamma': 1.4})
    op.compute_operators()
    n = op.dim
    q = np.zeros(15*n)
    q[:n] = np.repeat(op.r**2, nt)
    A, B = op.radial.matrices(1)
    derivative = spla.spsolve(A, B @ op.r**2)
    np.testing.assert_allclose(derivative, 2*op.r, atol=0.02)
    q[5*n:6*n] = np.repeat(derivative, nt)
    # Compact derivative constraints are the middle five blocks of rows.
    np.testing.assert_allclose((op._B @ q)[5*n:6*n], 0., atol=1e-12)


def test_sector_fourier_reduction_matches_augmented_pencil():
    import scipy.linalg as la
    import scipy.sparse as sp
    from scipy.optimize import linear_sum_assignment
    from examples.stability.compare_nsaxi_nscyl import fourier_block

    nr, nt = 6, 6
    op = NScyl(nr, nt, 0.2, 2.0, delta_theta=np.pi, ux_inner_bc='neumann',
               basestate={'rho': 1., 'P': 1., 'Ux': 0.5, 'kx': 1., 'gamma': 1.4})
    op.compute_operators()
    mode_spectra = {}
    for harmonic in (0, 1, -1, 3):
        A, M, _ = fourier_block(op, harmonic)
        reduced = la.eigvals(A, M)
        mode_spectra[harmonic] = reduced
        phase = np.exp(2j*np.pi*harmonic*np.arange(nt)/nt)
        lift = sp.kron(sp.eye(15*nr, format='csc'), sp.csc_matrix(phase[:, None]), format='csc')
        B = (lift.conj().T @ op._B @ lift / nt).toarray()
        mass = (lift.conj().T @ op._At @ lift / nt).toarray()
        ab = la.eigvals(1j*B, mass, homogeneous_eigvals=True)
        finite = np.abs(ab[1]) > 1e-8*np.max(np.abs(ab[1]))
        reference = ab[0, finite]/ab[1, finite]
        assert len(reference) == len(reduced)
        rows, cols = linear_sum_assignment(abs(reduced[:, None] - reference[None, :]))
        np.testing.assert_allclose(reduced[rows], reference[cols], atol=1e-8, rtol=1e-8)
    positive, negative = mode_spectra[1], mode_spectra[-1]
    rows, cols = linear_sum_assignment(abs(positive[:, None] - negative[None, :]))
    np.testing.assert_allclose(positive[rows], negative[cols], atol=1e-8, rtol=1e-8)
