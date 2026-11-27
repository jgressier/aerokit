#!/usr/bin/env python3
"""Solve u' = f, u(0) = 1/4 with two compact-FD strategies.

The exact solution is sin(2 pi x) + cos(4 pi x)/4 on [0, 1].
Run from the repository root with ``python -m examples.stability.compact_fd_linear_solve``.
"""
import argparse
from time import process_time

import numpy as np
import scipy.linalg as la
from scipy.sparse.linalg import spsolve

from aerokit.common.numcompactfd import CompactFiniteDifference


def solve(n):
    grid = CompactFiniteDifference(n, 0, 1)
    A, B = grid.matrices(1)
    A, B = A.tolil(), B.tolil()
    # Replace the derivative equation at x=0 with u(0)=1/4.
    A[0, :] = 0
    B[0, :] = 0
    A[0, 0] = B[0, 0] = 1
    A, B = A.tocsc(), B.tocsc()
    x = grid.x
    exact = np.sin(2*np.pi*x) + 0.25*np.cos(4*np.pi*x)
    f = 2*np.pi*np.cos(2*np.pi*x) - np.pi*np.sin(4*np.pi*x)
    # The interior compact row still couples to the known derivative at x=0.
    # Form the original right-hand side before replacing its boundary entry.
    original_A, _ = grid.matrices(1)
    rhs = original_A @ f
    rhs[0] = exact[0]

    start = process_time()
    D = la.solve(A.toarray(), B.toarray())
    dense = la.solve(D, la.solve(A.toarray(), rhs))
    dense_time = process_time() - start
    start = process_time()
    compact = spsolve(B, rhs)
    compact_time = process_time() - start
    return (dense_time, compact_time, np.linalg.cond(D), np.linalg.cond(B.toarray()),
            np.linalg.norm(dense - compact, np.inf), np.linalg.norm(compact - exact, np.inf))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--npoints', nargs='+', type=int, default=[51, 101, 201, 401])
    args = parser.parse_args()
    print('    N   dense CPU  compact CPU     cond(D)     cond(B)  difference       error')
    for n in args.npoints:
        print(('{:5d} ' + '{:11.3e} ' * 6).format(n, *solve(n)))


if __name__ == '__main__':
    main()
