#!/usr/bin/env python
#*****************************************************************************
#       Copyright (C) 2026 Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
#*****************************************************************************
r"""
The Householder LQ factorization written in C for the orthogonalization of
the Lyapunov vectors, compared with ``dgelqf`` and ``dorglq`` of LAPACK on
the same blocks, and the classical Gram-Schmidt process written in C,
compared with the Householder factorization on well-conditioned blocks.
"""

import numpy as np
import pytest

from surface_dynamics.interval_exchanges.lyapunov_exponents import _lq_factorization

ALGORITHMS = ['householder', 'lapack']


def factor(block, algorithm, lda=None):
    diagonal, q = _lq_factorization(block.tolist(), algorithm, lda)
    return np.array(diagonal), np.array(q)


def orthogonality(q):
    return np.abs(q @ q.T - np.eye(q.shape[0])).max()


def compare(block, lda=None):
    r"""
    Return the relative difference of the diagonals and the difference of
    the rows up to their signs, between the two algorithms.
    """
    dh, qh = factor(block, 'householder', lda)
    dl, ql = factor(block, 'lapack', lda)
    signs = np.sign((qh * ql).sum(axis=1))
    return (np.abs(dh - dl) / dl).max(), np.abs(qh - signs[:, None] * ql).max()


def nearly_dependent(rng, eps):
    r"""
    A 5 x 17 block whose row ``i`` is row 0 plus ``eps`` times a random row.
    """
    base = rng.uniform(-0.5, 0.5, 17)
    block = base + eps * rng.uniform(-0.5, 0.5, (5, 17))
    block[0] = base
    return block


@pytest.mark.parametrize("m,n,lda", [(2, 21, None), (5, 17, None), (6, 21, None),
                                     (20, 77, None), (100, 397, None), (5, 17, 9)])
@pytest.mark.parametrize("seed", range(5))
def test_random(m, n, lda, seed):
    block = np.random.default_rng(seed).uniform(-0.5, 0.5, (m, n))
    bound = 1e-12 if n > 77 else 1e-13
    for algorithm in ALGORITHMS:
        assert orthogonality(factor(block, algorithm, lda)[1]) < bound
    ddiag, drows = compare(block, lda)
    assert ddiag < 1e-12
    assert drows < 1e-12


@pytest.mark.parametrize("seed", range(20))
def test_graded(seed):
    # rows scaled by 1, 1e-3, ..., 1e-15: worst differences measured over
    # 200 seeds 4.2e-16 on the diagonal and 9.4e-16 on the rows
    scale = 10.0 ** -np.arange(0, 18, 3)
    block = np.random.default_rng(seed).uniform(-0.5, 0.5, (6, 21)) * scale[:, None]
    for algorithm in ALGORITHMS:
        assert orthogonality(factor(block, algorithm)[1]) < 1e-13
    ddiag, drows = compare(block)
    assert ddiag < 1e-13
    assert drows < 1e-13


@pytest.mark.parametrize("seed", range(20))
def test_nearly_dependent(seed):
    # a perturbation 1e-4 gives a condition number near 1e5: worst
    # differences measured over 200 seeds 5.5e-12 on the diagonal and
    # 1.0e-11 on the rows
    block = nearly_dependent(np.random.default_rng(seed), 1e-4)
    for algorithm in ALGORITHMS:
        assert orthogonality(factor(block, algorithm)[1]) < 1e-13
    ddiag, drows = compare(block)
    assert ddiag < 1e-9
    assert drows < 1e-9


@pytest.mark.parametrize("seed", range(20))
def test_nearly_dependent_backward(seed):
    # with a perturbation 1e-8 the condition number reaches 1e9 and any two
    # Householder factorizations differ in Q by about eps times it, so each
    # algorithm is checked on its own: the rows of the block lie in the span
    # of the rows of Q (worst relative residual measured over 200 seeds
    # 2.2e-15)
    block = nearly_dependent(np.random.default_rng(seed), 1e-8)
    for algorithm in ALGORITHMS:
        q = factor(block, algorithm)[1]
        assert orthogonality(q) < 1e-13
        residual = block - (block @ q.T) @ q
        assert np.abs(residual).max() / np.abs(block).max() < 1e-13


def test_zero_reflector():
    # row 0 has a single nonzero entry, on the diagonal: its reflector has
    # tau = 0 and leaves the other rows unchanged
    block = np.random.default_rng(0).uniform(-0.5, 0.5, (4, 17))
    block[0] = 0
    block[0, 0] = 2.0
    block[2, 3:] = 0
    for algorithm in ALGORITHMS:
        diagonal, q = factor(block, algorithm)
        assert orthogonality(q) < 1e-13
        assert diagonal[0] == 2.0
    ddiag, drows = compare(block)
    assert ddiag < 1e-12
    assert drows < 1e-12


@pytest.mark.parametrize("m,n,lda", [(2, 21, None), (5, 17, None), (6, 21, None),
                                     (20, 77, None), (100, 397, None), (5, 17, 9)])
@pytest.mark.parametrize("seed", range(5))
def test_gram_schmidt(m, n, lda, seed):
    # the classical Gram-Schmidt process loses orthogonality as the square
    # of the condition number, so it is only compared on well-conditioned
    # blocks, where it gives the diagonal of the Householder factorization
    block = np.random.default_rng(seed).uniform(-0.5, 0.5, (m, n))
    dg, qg = factor(block, 'gram-schmidt', lda)
    dh, _ = factor(block, 'householder', lda)
    assert orthogonality(qg) < 1e-12
    assert (np.abs(dg - dh) / dh).max() < 1e-12
