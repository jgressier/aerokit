"""Optional example checks: pytest examples/stability/NScyl/test_jet_example.py."""
from unittest.mock import patch

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment

from aerokit.stability.NS import NScyl
from examples.stability.NScyl.jet_validation_common import state, setup_cyl, kh_pair, fourier_block


def test_base_state_and_grids():
    for mach in (0.8, 1.5):
        jet = state(np.array([0., 1., 4.]), mach=mach)
        assert jet['Ux'][1] == 0.5 and jet['Ux'][-1] < 1e-10
        np.testing.assert_allclose(jet['Ux'][0]/np.sqrt(jet['gamma']*jet['P'][0]/jet['rho'][0]), mach)
    regular = setup_cyl(32, 6, degrees=30, strength=0)
    clustered = setup_cyl(32, 6, degrees=30, strength=2)
    np.testing.assert_allclose(np.diff(regular.r), np.diff(regular.r)[0])
    assert np.ptp(np.diff(clustered.r)) > 0.01
    np.testing.assert_allclose(clustered.r[[0, -1]], regular.r[[0, -1]])


def test_global_mode_selection():
    with patch('examples.stability.NScyl.jet_validation_common.fourier_block', side_effect=AssertionError):
        pair = kh_pair(32, 65, 6, 30, m=0)
    assert pair['angular_fraction'] > 0.9
    assert pair['dominant_m'] == 0 and pair['residual2'] < 1e-7
    assert abs(pair['omega1']-pair['omega2']) < 0.02


def test_comparison_fourier_spectrum_is_opt_in(capsys):
    from examples.stability.NScyl.compare_nsaxi_nscyl import compute_comparison, plot_results
    import matplotlib.pyplot as plt

    kwargs = dict(nr=16, nr_axi=33, ntheta=6, nev=4)
    with patch('examples.stability.NScyl.compare_nsaxi_nscyl.fourier_block', side_effect=AssertionError):
        cyl, spectra, values, kh = compute_comparison(**kwargs)
    assert len(values) == 4
    assert kh is not None and kh['m'] == 0
    with patch('examples.stability.NScyl.compare_nsaxi_nscyl.plot_velocity_maps', side_effect=AssertionError):
        figures = plot_results(cyl, spectra, values, kh)
    assert len(figures) == 3
    assert 'Skipping 2D eigenvector maps: the identified mode has m=0.' in capsys.readouterr().out
    for figure in figures:
        plt.close(figure)
    figures = plot_results(cyl, spectra, values, None)
    assert len(figures) == 2
    assert 'Skipping eigenvector plots: no KH candidate was identified.' in capsys.readouterr().out
    for figure in figures:
        plt.close(figure)
    _, _, full, _ = compute_comparison(**kwargs, fourier_spectrum=True)
    assert len(full) == 6*5*(16-2)


def test_comparison_respects_selected_azimuthal_mode():
    from examples.stability.NScyl.compare_nsaxi_nscyl import compute_comparison, plot_results
    import matplotlib.pyplot as plt

    cyl, spectra, values, kh = compute_comparison(nr=32, nr_axi=65, ntheta=6, nev=4, m=2)
    assert kh is not None and kh['m'] == 2
    figures = plot_results(cyl, spectra, values, kh)
    assert len(figures) == 4
    assert len(figures[-1].axes) == 8  # four fields and four colour bars
    for figure in figures:
        plt.close(figure)
    # Multiple identified modes share one spectrum/base figure; only m!=0
    # produces a 2D velocity map.
    figures = plot_results(cyl, spectra, values, [dict(kh, m=0), kh])
    assert len(figures) == 5
    assert len(figures[-1].axes) == 8
    for figure in figures:
        plt.close(figure)


def test_fourier_reduction_matches_augmented_pencil():
    nr, nt = 6, 6
    op = NScyl(nr, nt, 0.2, 2., delta_theta=np.pi, ux_inner_bc='neumann',
               basestate={'rho': 1., 'P': 1., 'Ux': 0.5, 'kx': 1., 'gamma': 1.4})
    op.compute_operators()
    mode_spectra = {}
    for harmonic in (0, 1, -1, 3):
        A, M, _ = fourier_block(op, harmonic)
        reduced = mode_spectra[harmonic] = la.eigvals(A, M)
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
