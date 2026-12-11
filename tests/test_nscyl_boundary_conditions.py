"""Boundary rows of the sparse augmented NScyl operator."""

import numpy as np
import pytest

from aerokit.stability.NS import NSCYL_VARIABLES, NScyl


def make_operator(**kwargs):
    state = {'rho': 1., 'P': 1., 'Ux': 0.5, 'kx': 1., 'gamma': 1.4}
    return NScyl(8, 6, 0.1, 2., basestate=state, **kwargs)


@pytest.mark.parametrize('inner,outer', [
    ({}, {}),
    ({name: 'neumann' for name in NSCYL_VARIABLES}, {}),
    ({'ux': 'neumann', 'rho': 'neumann'}, {'ur': 'neumann', 'rt': 'neumann'}),
])
def test_boundary_row_selection(inner, outer):
    op = make_operator(inner_bc=inner, outer_bc=outer)
    op.compute_operators()
    n, nt = op.dim, op.ntheta
    for offset, spec in ((0, inner), (n-nt, outer)):
        for variable, name in enumerate(NSCYL_VARIABLES):
            for j in range(nt):
                point = offset+j
                row = variable*n+point
                col = (variable + (5 if spec.get(name) == 'neumann' else 0))*n+point
                np.testing.assert_array_equal(op._B.getrow(row).indices, [col])
                np.testing.assert_array_equal(op._B.getrow(row).data, [1])
                assert op._At.getrow(row).nnz == 0


def test_legacy_defaults_and_explicit_mapping_precedence():
    legacy = make_operator(ux_inner_bc='neumann')
    assert legacy.inner_bc == {'rho': 'neumann', 'ux': 'neumann',
                               'ur': 'dirichlet', 'utheta': 'dirichlet',
                               'rt': 'neumann'}
    explicit = make_operator(ux_inner_bc='neumann', inner_bc={'ux': 'dirichlet'})
    assert all(value == 'dirichlet' for value in explicit.inner_bc.values())
    assert all(value == 'dirichlet' for value in explicit.outer_bc.values())


def test_bad_boundary_conditions():
    with pytest.raises(ValueError, match='unknown boundary variables'):
        make_operator(inner_bc={'p': 'dirichlet'})
    with pytest.raises(ValueError, match='dirichlet.*neumann'):
        make_operator(outer_bc={'ux': 'radiation'})
    with pytest.raises(TypeError, match='mapping'):
        make_operator(inner_bc='neumann')
