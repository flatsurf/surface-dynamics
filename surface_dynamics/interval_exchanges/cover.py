r"""
Permutation cover

This module deals with combinatorial data for covering of connected
components of strata of Abelian and quadratic differentials. The main
feature is to be able to compute Lyapunov exponents.

.. TODO::

    It should be possible to compute the KZ action directly on isotypical
    components. That would dramatically reduce the dimension of the space!
"""
# *************************************************************************
# Copyright (C) 2015-20l6 Charles Fougeron <charlesfougeron@gmail.com>
#               2015-2021 Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
# *************************************************************************
import numpy as np

from sage.misc.misc_c import prod

from sage.categories.additive_groups import AdditiveGroups
from sage.categories.groups import Groups
from sage.groups.perm_gps.permgroup import PermutationGroup
from sage.groups.libgap_group import GroupLibGAP

from sage.misc.cachefunc import cached_method
from sage.libs.gap.libgap import libgap
from sage.libs.gap.element import GapElement
from sage.rings.integer import Integer

from surface_dynamics.misc.permutation import perm_invert
from surface_dynamics.interval_exchanges.template import PermutationIET

_MulGroups = Groups()
_AddGroups = AdditiveGroups()

try:
    libgap_fail = libgap.fail
except AttributeError:
    # broken in old SageMath
    libgap_fail = libgap.eval("fail")


def to_gap(g):
    try:
        return libgap(g)
    except ValueError:
        # NOTE: the matrix interface is weird in SageMath < 9.0
        import sage.libs.gap.element
        g = g._gap_()
        if not isinstance(g, sage.libs.gap.element.GapElement):
            raise
        return g


def _product_rank(A, M, norm_A=None):
    r"""
    Return the rank of the product ``A @ M`` of two floating point
    matrices.

    The singular values of the product are counted above `10^{-9} |A|
    |M|`, `|\cdot|` the spectral norm. The tolerance is relative to the
    norms of the two factors: the default one of
    ``numpy.linalg.matrix_rank``, relative to the norm of the product,
    gives a full rank to a product that is zero up to rounding. It covers
    the rounding of the product, about `n \epsilon |A| |M|` for `n` its
    largest dimension, and the error of a projector computed in floating
    point through an eigendecomposition, which is a small multiple of it.

    INPUT:

    - ``A``, ``M`` -- two real arrays

    - ``norm_A`` -- the spectral norm of ``A``, if known

    EXAMPLES:

    The mean over three points and its complement, whose product is zero
    up to rounding::

        sage: import numpy as np
        sage: from surface_dynamics.interval_exchanges.cover import _product_rank
        sage: Z = np.full((3, 3), 1 / 3)
        sage: Q = np.identity(3) - Z
        sage: _product_rank(Z, Q), int(np.linalg.matrix_rank(Z @ Q))
        (0, 1)
        sage: _product_rank(np.identity(3), Q)
        2
    """
    P = A @ M
    if P.size == 0:
        return 0
    if norm_A is None:
        norm_A = np.linalg.norm(A, 2)
    s = np.linalg.svd(P, compute_uv=False)
    tol = 1e-9 * norm_A * np.linalg.norm(M, 2)
    return int(np.sum(s > tol))


def _float_array(m):
    r"""
    Return the Sage matrix ``m`` as a two-dimensional numpy array of floats.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.cover import _float_array
        sage: _float_array(matrix(ZZ, 2, 3, range(6)))
        array([[0., 1., 2.],
               [3., 4., 5.]])
    """
    return np.array(m.list(), dtype=float).reshape(m.nrows(), m.ncols())


def _check_isotypic_group(isotypic_group):
    r"""
    Raise a ``ValueError`` unless ``isotypic_group`` is ``'deck'`` or
    ``'monodromy'``.

    TESTS::

        sage: from surface_dynamics.interval_exchanges.cover import _check_isotypic_group
        sage: _check_isotypic_group('deck')
        sage: _check_isotypic_group('automorphism')
        Traceback (most recent call last):
        ...
        ValueError: isotypic_group must be 'deck' or 'monodromy', not 'automorphism'
    """
    if isotypic_group != 'deck' and isotypic_group != 'monodromy':
        raise ValueError("isotypic_group must be 'deck' or 'monodromy', not %r" % (isotypic_group,))


class PermutationCover:
    r"""
    An interval exchange permutation together with covering data.

    Let `\pi` be the combinatorial data of an interval exchange transformation
    (or linear involution) on the alphabet `{1, 2, \ldots, m\}`. A cover of
    degree `d` is given by a list of permutations `\sigma_i \in S_d` for each `i
    \in \{1, 2, \ldots, m\}`.

    In order to do so, each interval on the base surface should come with an
    orientation. This orientation is automatically chosen by convention
    according to a clockwise orientation of the surface. The two copies of any
    interval have to be oriented alternatively in this chosen orientation and
    in the opposite to it.

    This convention is made such that the permutation associated to each interval
    is the action of the path going into the interval oriented according to
    the clockwise orientation and going out of the other one.

    This class store three attributes

    - ``_base`` -- combinatorial data of an i.e.t. or a l.i.

    - ``_degree_cover`` -- (integer) degree of the cover

    - ``_permut_cover`` -- list of permutations describing the cover

    - ``_inv_permut_cover`` -- list of inverses of ``_permut_cover``
    """
    def __init__(self, base, degree, perms) -> None:
        r"""
        TESTS::

            sage: from surface_dynamics import *
            sage: from surface_dynamics.interval_exchanges.cover import PermutationCover
            sage: p1 = iet.Permutation('a b c', 'c b a')
            sage: PermutationCover(p1, 2, [[0,1],[1,0],[1,0]])
            Covering of degree 2 of the permutation:
            a b c
            c b a

            sage: PermutationCover(p1, 2, [[0,1],[0,1],[0,1]])
            Traceback (most recent call last):
            ...
            ValueError: the cover is not connected

            sage: p1 = iet.Permutation('a b c d', 'b a d c')
            sage: PermutationCover(p1, 2, [[0,1],[1,0],[1,0]])
            Traceback (most recent call last):
            ...
            ValueError: the base must be irreducible

            sage: p2 = iet.Permutation('a b', 'b a')
            sage: PermutationCover(p2, 0, [[], []])
            Traceback (most recent call last):
            ...
            ValueError: the degree of the cover must be positive
        """
        if not base.is_irreducible():
            raise ValueError("the base must be irreducible")
        if degree == 0:
            raise ValueError("the degree of the cover must be positive")

        from surface_dynamics.misc.permutation import perms_are_transitive
        if not perms_are_transitive(perms):
            raise ValueError("the cover is not connected")

        self._base = base.__copy__()
        self._degree_cover = degree
        self._permut_cover = perms[:]
        self._inv_permut_cover = [perm_invert(p) for p in perms]

    def degree(self):
        return self._degree_cover

    def __repr__(self) -> str:
        r"""
        A representation of the generalized permutation cover.

        INPUT:

        - ``sep`` - (default: '\n') a separator for the two intervals

        OUTPUT:

        string -- the string that represents the permutation

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p1 = iet.Permutation('a b c', 'c b a')
            sage: p1.cover(['(1,2)', '(1,3)', '(2,3)'])
            Covering of degree 3 of the permutation:
            a b c
            c b a
        """
        s = 'Covering of degree %i of the permutation:\n' % (self.degree())
        s += str(self._base)
        return s

    def __eq__(self, other) -> bool:
        r"""
        TESTS::

            sage: from surface_dynamics import *
            sage: p1 = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: p2 = iet.GeneralizedPermutation('a a b',' b c c')
            sage: p3 = iet.GeneralizedPermutation('a a b b', 'c c')
            sage: p1.cover(['(1)', '(1)', '(1)']) == p2.cover(['(1)', '(1)', '(1)'])
            True
            sage: p1.cover(['(1,2)', '', '']) == p1.cover(['(1,2)', '(1,2)', ''])
            False
            sage: p1.cover(['(1)', '(1)', '(1)']) == p3.cover(['(1)', '(1)', '(1)'])
            False

            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: G = Zmod(5)
            sage: p.regular_cover(G, [0, 1, 2]) == p.regular_cover(G, [0, 1, 2])
            True
            sage: p.regular_cover(G, [0, 1, 2]) == p.regular_cover(G, [1, 2, 0])
            False
        """
        return type(self) == type(other) and \
            self._base == other._base and \
            self.degree() == other.degree() and \
            self._permut_cover == other._permut_cover

    def __ne__(self, other) -> bool:
        r"""
        TESTS::

            sage: from surface_dynamics import *
            sage: p1 = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: p2 = iet.GeneralizedPermutation('a a b',' b c c')
            sage: p3 = iet.GeneralizedPermutation('a a b b', 'c c')
            sage: p1.cover(['(1)', '(1)', '(1)']) != p2.cover(['(1)', '(1)', '(1)'])
            False
            sage: p1.cover(['(1,2)', '', '']) != p1.cover(['(1,2)', '(1,2)', ''])
            True
            sage: p1.cover(['(1)', '(1)', '(1)']) != p3.cover(['(1)', '(1)', '(1)'])
            True

            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: G = Zmod(5)
            sage: p.regular_cover(G, [0, 1, 2]) != p.regular_cover(G, [0, 1, 2])
            False
            sage: p.regular_cover(G, [0, 1, 2]) != p.regular_cover(G, [1, 2, 0])
            True
        """
        return type(self) != type(other) or \
            self._base != other._base or \
            self.degree() != other.degree() or \
            self._permut_cover != other._permut_cover

    def __len__(self):
        r"""
        TESTS::

            sage: from surface_dynamics import *
            sage: p1 = iet.Permutation('a b c', 'c b a')
            sage: p2 = p1.cover(['(1,2)', '(1,3)', '(2,3)'])
            sage: len(p2)
            3
        """
        return len(self._base)

    def __getitem__(self, i):
        r"""
        TESTS::

            sage: from surface_dynamics import *
            sage: p1 = iet.Permutation('a b c', 'c b a')
            sage: p2 = p1.cover(['(1,2)', '(1,3)', '(2,3)'])
            sage: p2[0]
            ['a', 'b', 'c']
            sage: p2[1]
            ['c', 'b', 'a']
        """
        return self._base[i]

    def base(self):
        r"""
        Return the combinatorial data corresponding to the base of this cover.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2,3)','(1,3)','(1,2)'])
            sage: q = c.base()
            sage: q
            a b b
            c c a
            sage: q == p
            True
        """
        return self._base

    def __copy__(self):
        r"""
        TESTS::

            sage: from surface_dynamics import *
            sage: p1 = iet.Permutation('a b c', 'c b a')
            sage: p2 = p1.cover(['(1,2)', '(1,3)', '(2,3)'])
            sage: p2 == p2.__copy__()
            True
        """
        q = PermutationCover(self._base.__copy__(), self.degree(), self._permut_cover[:])
        return q

    def covering_data(self, label):
        r"""
        Return the permutation associated to the given ``label``.

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = Stratum([1,1,-1,-1], k=2).components()[0].permutation_representative()
            sage: pc = p.orientation_cover()
            sage: pc
            Covering of degree 2 of the permutation:
            0 1 2 3 3
            2 1 4 4 0

            sage: pc.covering_data(1)
            ()
            sage: pc.covering_data(3)
            (1,2)
        """
        from sage.groups.perm_gps.permgroup_named import SymmetricGroup
        S = SymmetricGroup(self.degree())
        return S([i + 1 for i in self.covering_data_tuple(label)])

    def covering_data_tuple(self, label):
        r"""
        Return the permutation associated to the given ``label`` as a tuple on
        `\{0, 1, \ldots, d-1\}` where `d` is the degree of the cover.

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = Stratum([1,1,-1,-1], k=2).components()[0].permutation_representative()
            sage: pc = p.orientation_cover()
            sage: pc
            Covering of degree 2 of the permutation:
            0 1 2 3 3
            2 1 4 4 0

            sage: pc.covering_data_tuple(1)
            [0, 1]
            sage: pc.covering_data_tuple(3)
            [1, 0]
        """
        return self._permut_cover[self._base.alphabet().rank(label)]

    def interval_diagram(self, sign=False) -> list:
        r"""
        Return the interval diagram.

        This is the permutation induced on the subintervals of this cover while
        we turn around the singularities. This is mainly used to compute the
        stratum of this permutation.

        OUTPUT:

        A list of lists of pairs ``(label, index of interval)`` if
        ``sign=False`` or a list of triples ``(label, index of interval,
        sign)``.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: c = p.cover(['(1,2)','(1,3)','(1,4)'])
            sage: c.interval_diagram()
            [[('a', 1), ('a', 0)],
             [('a', 2)],
             [('a', 3)],
             [('a', 0), ('b', 1), ('a', 1), ('b', 0), ('a', 2), ('b', 2)],
             [('a', 3), ('b', 3)],
             [('b', 2), ('c', 2), ('b', 0), ('c', 0), ('b', 3), ('c', 3)],
             [('b', 1), ('c', 1)],
             [('c', 3), ('c', 0)],
             [('c', 1)],
             [('c', 2)]]

            sage: c.interval_diagram(sign=True)
                [[('a', 1, -1), ('a', 0, -1)],
                 [('a', 2, -1)],
                 [('a', 3, -1)],
                 [('a', 0, 1), ('b', 1, 1), ..., ('b', 2, 1)],
                 [('a', 3, 1), ('b', 3, 1)],
                 [('b', 2, -1), ('c', 2, 1), ..., ('c', 3, 1)],
                 [('b', 1, -1), ('c', 1, 1)],
                 [('c', 3, -1), ('c', 0, -1)],
                 [('c', 1, -1)],
                 [('c', 2, -1)]]
        """
        base_diagram = self._base.interval_diagram(glue_ends=False, sign=True)
        singularities = []

        alphabet = self._base.alphabet()
        rank = alphabet.rank

        def perm(ss, label):
            return self._permut_cover[rank(label)] if ss == 1 else \
                self._inv_permut_cover[rank(label)]

        for orbit in base_diagram:
            cover_copies = set(range(self.degree()))
            while cover_copies:
                d = d_init = cover_copies.pop()
                singularity = []
                while True:
                    # lift a loop from downstair
                    for base_singularity in orbit:
                        label, s = base_singularity
                        if s == -1:
                            dd = perm(s, label)[d]
                        else:
                            dd = d
                        singularity.append((label, dd, s) if sign
                                           else (label, dd))
                        d = perm(s, label)[d]

                    # if it closes, break the loop
                    if d == d_init:
                        break
                    else:
                        cover_copies.remove(d)

                singularities.append(singularity)

        return singularities

    def _delta2(self):
        r"""
        Matrix `\delta_2: C_2 -> C_1` from the `2`-cycles to the `1`-cycles.

        The matrix acts on the left. The basis of `C1` (corresponding to
        columns) is ordered first by index in the cover and then by index in the
        base.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a b b', 'c c a')
            sage: c = p.cover(['(1)', '(1)', '(1)'])
            sage: c._delta2()
            [0 0 0]
            sage: c = p.cover(['(1,2)', '(1,3)', '(1,4)'])
            sage: c._delta2()
            [ 1  1  1 -1  0  0  0 -1  0  0  0 -1]
            [-1  0  0  1  0  0  0  0  0  0  0  0]
            [ 0 -1  0  0  0  0  0  1  0  0  0  0]
            [ 0  0 -1  0  0  0  0  0  0  0  0  1]
        """
        gens = [(i, a) for i in range(self.degree())
                for a in self._base.letters()]
        gen_indices = {g: i for i, g in enumerate(gens)}
        B = []
        p = self._base
        signs = p._canonical_signs()[1]
        for k in range(self.degree()):
            border = [0] * len(gens)
            for i in range(2):
                for j in range(len(p[i])):
                    if signs[i][j] == -1:
                        perm_cover = self.covering_data_tuple(p[i][j])
                        border[gen_indices[(perm_cover.index(k), p[i][j])]] += -1
                    elif signs[i][j] == 1:
                        border[gen_indices[(k, p[i][j])]] += 1
                    else:
                        RuntimeError
            B.append(border)

        from sage.matrix.constructor import matrix
        from sage.rings.integer_ring import ZZ
        return matrix(ZZ, B)

    def _delta1(self):
        r"""
        Matrix `\delta_1: C_1 -> C_0` from the `1`-chains to the `0`-chains

        The matrix acts on the left. The basis of `C_1` (corresponding to
        rows) is ordered first by index in the cover and then by index in the
        base. The basis of `C_0` is ordered as given by the method
        :meth:`interval_diagram`.

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1)', '(1)', '(1)'])
            sage: m = c._delta1()
            sage: m
            [-1  1  0  0]
            [ 1  0 -1  0]
            [ 0  1  0 -1]
            sage: m.ncols() == len(c.profile())
            True
            sage: m.nrows() == len(c) * c.degree()
            True

            sage: c = p.cover(['(1,2)', '(1,3)', '(1,4)'])
            sage: (c._delta2() * c._delta1()).is_zero()
            True

            sage: a,b = QuaternionGroup().gens()
            sage: p = iet.Permutation('a b', 'b a')
            sage: c = p.cover([a, b])
            sage: assert c._delta1().nrows() == 2 * 8  # number of edges
            sage: assert c._delta1().ncols() == 4      # number of vertices
            sage: assert c._delta2().nrows() == 8      # number of faces
            sage: assert c._delta2().ncols() == 2 * 8  # number of edges
            sage: (c._delta2() * c._delta1()).is_zero()
            True

            sage: p = iet.GeneralizedPermutation('a a b c d b e', 'e f d c f')
            sage: c = p.cover(['(1,2,3,4)', '(1,3)', '(1,2)', '(2,3)', '(1,3,4)', '()'])
            sage: (c._delta2() * c._delta1()).is_zero()
            True
        """
        singularities = self.interval_diagram(sign=True)
        sing_to_index = {s: i for i, sing in enumerate(singularities)
                         for s in sing}
        nb_sing = len(singularities)
        borders = []
        for d in range(self.degree()):
            for a in self._base.alphabet():
                border_side = [0] * nb_sing
                border_side[sing_to_index[(a, d, +1)]] += 1
                border_side[sing_to_index[(a, d, -1)]] += -1
                borders.append(border_side)

        from sage.matrix.constructor import matrix
        from sage.rings.integer_ring import ZZ
        return matrix(ZZ, borders)

    def profile(self) -> list:
        r"""
        Return the profile of the surface.

        The *profile* of a translation surface is the list of angles of
        singularities in the surface divided by pi.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.Permutation('a b', 'b a')
            sage: p.cover(['(1,2)', '(1,3)']).profile()
            [6]
            sage: p.cover(['(1,2,3)','(1,4)']).profile()
            [6, 2]
            sage: p.cover(['(1,2,3)(4,5,6)','(1,4,7)(2,5)(3,6)']).profile()
            [6, 2, 2, 2, 2]

            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: p.cover(['(1,2)', '()', '(1,2)']).profile()
            [2, 2, 2, 2]
        """
        from sage.combinat.partition import Partition
        from sage.groups.perm_gps.permgroup_named import SymmetricGroup

        s = []

        base_diagram = self._base.interval_diagram(sign=True, glue_ends=True)
        p_id = SymmetricGroup(self.degree()).identity()
        for orbit in base_diagram:
            flat_orbit = []
            for x in orbit:
                if isinstance(x[0], tuple):
                    flat_orbit.extend(x)
                else:
                    flat_orbit.append(x)
            p = p_id
            for lab, sign in flat_orbit:
                q = self.covering_data(lab)
                if sign == -1:
                    q = q.inverse()
                p = p*q
            for c in p.cycle_type():
                s.append(len(orbit)*c)

        return Partition(sorted(s, reverse=True))

    def is_orientable(self) -> bool:
        r"""
        Test whether this permutation cover has an orientable foliation.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: from itertools import product
            sage: it = iter(product(('()', '(1,2)'), repeat=3))
            sage: next(it)
            ('()', '()', '()')

            sage: for cov in it:
            ....:     c = p.cover(cov)
            ....:     print("%28s %s" % (cov, c.is_orientable()))
            ('()', '()', '(1,2)') False
            ('()', '(1,2)', '()') False
            ('()', '(1,2)', '(1,2)') False
            ('(1,2)', '()', '()') False
            ('(1,2)', '()', '(1,2)') True
            ('(1,2)', '(1,2)', '()') False
            ('(1,2)', '(1,2)', '(1,2)') False
        """
        from surface_dynamics.interval_exchanges.template import PermutationIET
        if isinstance(self._base, PermutationIET):
            return True
        if any(x % 2 for x in self.profile()):
            return False

        # here we unfold the holonomy, i.e. try to orient each copy with +1
        # or -1
        signs = [+1] + [None] * (self.degree() - 1)
        todo = [0]
        A = self._base.alphabet()
        p0 = set(map(A.rank, self._base[0]))
        p1 = set(map(A.rank, self._base[1]))
        inv_letters = p0.symmetric_difference(p1)
        while todo:
            i = todo.pop()
            s = signs[i]
            assert s is not None
            for j in inv_letters:
                ii = self._permut_cover[j][i]
                if signs[ii] is None:
                    signs[ii] = -s
                    todo.append(ii)
                elif signs[ii] != -s:
                    return False
        return True

    @cached_method
    def monodromy(self):
        r"""
        Return the monodromy of this covering.

        That it to say the permutation group generated by the action of the
        fundamental group.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: p.cover(['(1,2,3)', '(1,3,2)', '']).monodromy()
            Permutation Group with generators [(1,2,3), (1,3,2), ()]
            sage: p.cover(['(1,2)', '(1,3)', '']).monodromy()
            Permutation Group with generators [(1,2), (1,3), ()]
        """
        return PermutationGroup([self.covering_data(a)
                                 for a in self._base.letters()],
                                canonicalize=False)

    @cached_method
    def automorphism_group(self):
        r"""
        Return the deck group of the cover.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: p.cover(['(1,2,3)', '(1,3,2)', '']).automorphism_group()
            Permutation Group with generators [(1,2,3), (1,3,2)]
            sage: p.cover(['(1,2)', '(1,3)', '']).automorphism_group()
            Permutation Group with generators [()]
        """
        from sage.groups.perm_gps.permgroup_named import SymmetricGroup

        Sd = SymmetricGroup(self.degree())
        G = libgap.Subgroup(Sd, [self.covering_data(a) for a in self._base.letters()])
        C = libgap.Centralizer(Sd, G)

        return PermutationGroup(libgap.GeneratorsOfGroup(C).sage())

    group = automorphism_group

    def stratum(self, fake_zeros=True):
        r"""
        Return the stratum of the covering translation or half-translation surface.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')

            sage: p.cover(['(1,2)', '()', '(1,2)']).stratum()
            H_1(0^4)
            sage: p.cover(['(1,2)', '()', '(1,2)']).stratum(fake_zeros=False)
            H_1(0)

            sage: p.cover(['(1,2)', '(1,2)', '(1,2)']).stratum()
            Q_0(0^2, -1^4)
            sage: p.cover(['(1,2)', '(1,2)', '(1,2)']).stratum(fake_zeros=False)
            Q_0(-1^4)

        TESTS::

            sage: from surface_dynamics import *
            sage: p1 = Permutation('(1,2,3)(4,5,6,7,8,9)(10,11)')
            sage: p2 = Permutation('(1,3,5,7,9)(6,10)')
            sage: Origami(p1, p2).stratum()
            H_6(10)
            sage: iet.Permutation('a b', 'b a').cover([p1, p2]).stratum()
            H_6(10)

            sage: p1 = Permutation('(1,2)(3,4)(5,6)(7,8,9,10)')
            sage: p2 = Permutation('(2,3)(4,5)(6,7)')
            sage: Origami(p1, p2).stratum()
            H_4(3^2)
            sage: iet.Permutation('a b', 'b a').cover([p1, p2]).stratum(fake_zeros=False)
            H_4(3^2)

            sage: p1 = Permutation('(1,2,3,4)(5,6,7,8,9,10)')
            sage: p2 = Permutation('(4,5)(8,10)')
            sage: Origami(p1, p2).stratum()
            H_3(2, 1^2)
            sage: iet.Permutation('a b', 'b a').cover([p1, p2]).stratum(fake_zeros=False)
            H_3(2, 1^2)
        """
        Z = [x-2 for x in self.profile() if fake_zeros or x != 2]
        if not Z:
            Z = [0]

        from surface_dynamics.flat_surfaces.abelian_strata import Stratum
        if self.is_orientable():
            return Stratum([z//2 for z in Z], k=1)
        else:
            return Stratum(Z, k=2)

    def genus(self):
        r"""
        Return the genus of the covering translation surface.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: p.cover(['(1,2)', '()', '(1,2)']).genus()
            1
            sage: p.cover(['(1,2)', '(1,2)', '(1,2)']).genus()
            0

        TESTS::

            sage: from surface_dynamics import *
            sage: o = Stratum([1,2,3,4], k=1).one_component().one_origami()
            sage: assert(o.genus() == Stratum([1,2,3,4], k=1).surface_genus())
            sage: qc = Stratum([1,2,3,4,-1,-1], k=2).one_component()
            sage: p = qc.permutation_representative()
            sage: assert(p.orientation_cover().genus() == qc.orientation_cover_component().surface_genus())
        """
        p = self.profile()
        return Integer((sum(p)-2*len(p))/4+1)

    def isotypic_projection_matrix(self, i, floating_point=False):
        r"""
        Return the projection onto the ``i``-th isotypic component.

        INPUT:

        - ``i`` -- integer

        - ``floating_point`` -- boolean (default ``False``), if ``False`` return
          an exact SageMath matrix and if ``True`` return a numpy array of
          floating point numbers

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2,3)','(1,3,2)','()'])
            sage: c.isotypic_projection_matrix(0)
            [1/3   0   0 1/3   0   0 1/3   0   0]
            [  0 1/3   0   0 1/3   0   0 1/3   0]
            [  0   0 1/3   0   0 1/3   0   0 1/3]
            [1/3   0   0 1/3   0   0 1/3   0   0]
            [  0 1/3   0   0 1/3   0   0 1/3   0]
            [  0   0 1/3   0   0 1/3   0   0 1/3]
            [1/3   0   0 1/3   0   0 1/3   0   0]
            [  0 1/3   0   0 1/3   0   0 1/3   0]
            [  0   0 1/3   0   0 1/3   0   0 1/3]
            sage: c.isotypic_projection_matrix(0, True)
            array([[0.33333333, 0.        , 0.        , 0.33333333, 0.        ,
                    0.        , 0.33333333, 0.        , 0.        ],
                   [0.        , 0.33333333, 0.        , 0.        , 0.33333333,
                    0.        , 0.        , 0.33333333, 0.        ],
                   [0.        , 0.        , 0.33333333, 0.        , 0.        ,
                    0.33333333, 0.        , 0.        , 0.33333333],
                   [0.33333333, 0.        , 0.        , 0.33333333, 0.        ,
                    0.        , 0.33333333, 0.        , 0.        ],
                   [0.        , 0.33333333, 0.        , 0.        , 0.33333333,
                    0.        , 0.        , 0.33333333, 0.        ],
                   [0.        , 0.        , 0.33333333, 0.        , 0.        ,
                    0.33333333, 0.        , 0.        , 0.33333333],
                   [0.33333333, 0.        , 0.        , 0.33333333, 0.        ,
                    0.        , 0.33333333, 0.        , 0.        ],
                   [0.        , 0.33333333, 0.        , 0.        , 0.33333333,
                    0.        , 0.        , 0.33333333, 0.        ],
                   [0.        , 0.        , 0.33333333, 0.        , 0.        ,
                    0.33333333, 0.        , 0.        , 0.33333333]])

        TESTS::

            sage: from surface_dynamics import *
            sage: import numpy as np
            sage: p = iet.Permutation('a b', 'b a')

            sage: Q = QuaternionGroup()
            sage: a,b = Q.gens()
            sage: pp = p.regular_cover(Q, [a, b])
            sage: for i in range(5):
            ....:     m1 = pp.isotypic_projection_matrix(i, True)
            ....:     m2 = pp.isotypic_projection_matrix(i, False).n().numpy()
            ....:     assert m1.shape == m2.shape and np.allclose(m1, m2)

            sage: G = SL(2, 4)
            sage: a, b = G.gens()
            sage: pp = p.regular_cover(G, [a, b])
            sage: for i in range(5):
            ....:     m1 = pp.isotypic_projection_matrix(i, True)
            ....:     m2 = pp.isotypic_projection_matrix(i, False).n().numpy()
            ....:     assert m1.shape == m2.shape and np.allclose(m1, m2)
        """
        from sage.matrix.special import identity_matrix
        from surface_dynamics.misc.group_representation import isotypic_projection_matrix
        if floating_point:
            m = isotypic_projection_matrix(
                   self.automorphism_group(),
                   self.degree(),
                   self._real_characters()[0][i],
                   self._real_characters()[1][i],
                   self._cc_mats(),
                   True)
            return np.hstack(np.hstack(np.tensordot(m, np.identity(len(self._base)), 0)))
        else:
            m = isotypic_projection_matrix(
                   self.automorphism_group(),
                   self.degree(),
                   self._real_characters()[0][i],
                   self._real_characters()[1][i],
                   self._cc_mats(),
                   False)
            return m.tensor_product(identity_matrix(len(self._base)), subdivide=False)

    @cached_method
    def _cc_mats(self):
        r"""
        The projection given by the conjugacy class.

        This is cached to speed up the computation of the projection matrices.
        See :meth:`~flatsurf.misc.group_representation.conjugacy_class_matrix`
        for more information.

        TESTS::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: pp = p.cover(['(1,2,3)','(1,3,2)','()'])
            sage: pp._cc_mats()
            (
            [1 0 0]  [0 1 0]  [0 0 1]
            [0 1 0]  [0 0 1]  [1 0 0]
            [0 0 1], [1 0 0], [0 1 0]
            )

            sage: G = SL(2, 2)
            sage: a = G([[1,1],[0,1]])
            sage: b = G([[1,0],[1,1]])
            sage: c = G([[0,1],[1,0]])
            sage: pp = p.regular_cover(G, [a,b,c])
            sage: pp._cc_mats()
            (
            [1 0 0 0 0 0]  [0 1 0 1 0 1]  [0 0 1 0 1 0]
            [0 1 0 0 0 0]  [1 0 1 0 1 0]  [0 0 0 1 0 1]
            [0 0 1 0 0 0]  [0 1 0 1 0 1]  [1 0 0 0 1 0]
            [0 0 0 1 0 0]  [1 0 1 0 1 0]  [0 1 0 0 0 1]
            [0 0 0 0 1 0]  [0 1 0 1 0 1]  [1 0 1 0 0 0]
            [0 0 0 0 0 1], [1 0 1 0 1 0], [0 1 0 1 0 0]
            )
        """
        from surface_dynamics.misc.group_representation import conjugacy_class_matrix, \
            regular_conjugacy_class_matrix

        G = self.group()
        if G is self.automorphism_group():
            mats = []
            for cl in libgap(G).ConjugacyClasses():
                m = conjugacy_class_matrix(cl, self.degree())
                m.set_immutable()
                mats.append(m)
        else:
            G = self._gap_grp
            mats = []
            for cl in G.ConjugacyClasses():
                m = regular_conjugacy_class_matrix(cl, G)
                m.set_immutable()
                mats.append(m)
        return tuple(mats)

    @cached_method
    def _real_characters(self, group='deck') -> tuple:
        r"""
        The real characters of the automorphism group (``group='deck'``) or
        of the monodromy group (``group='monodromy'``)

        OUTPUT:

        - table of characters

        - degrees

        For more information see
        :func:`~flatsurf.misc.group_representation.real_characters`.

        The cache holds one table per value of ``group``, at most two, each
        of (number of classes)^2 values; it is cleared by
        ``self._real_characters.clear_cache()``.

        TESTS::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2,3)','(1,3,2)','()'])
            sage: c._real_characters()
            ([(1, 1, 1), (2, -1, -1)], [1, 1])
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: c._real_characters('monodromy')
            ([(1, -1, 1), (2, 0, -1), (1, 1, 1)], [1, 2, 1])
        """
        from surface_dynamics.misc.group_representation import real_characters
        _check_isotypic_group(group)
        if group == 'monodromy':
            return real_characters(self._monodromy_gap_group())
        return real_characters(self.group())

    @cached_method
    def _monodromy_gap_group(self):
        r"""
        Return the monodromy group as a GAP permutation group, generated by
        the permutations of the sheets of the letters (some of them may be
        the identity).

        Its conjugacy classes, in GAP's order, index the characters of the
        monodromy group.

        The cache holds this one GAP group, with what GAP stores on it once
        computed (its classes, its character table); it is cleared by
        ``self._monodromy_gap_group.clear_cache()``.

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: p.cover(['(1,2)','(1,3)','()'])._monodromy_gap_group().Size()
            6
        """
        return libgap.Group([libgap.PermList([int(i) + 1 for i in p]) for p in self._permut_cover])

    @cached_method
    def _monodromy_parts(self):
        r"""
        Return the parts of the isotypic decomposition of the sheets by the
        monodromy group, with their half dimensions in absolute cohomology.

        `G` the monodromy group acting on the `N` sheets and `H` the
        stabilizer of a sheet, `\CC^N = \CC[G/H]`. The part of a real type
        `\chi` of `G` (a complex character with its conjugate) is the image
        of its central idempotent `e_\chi`, zero unless `\chi^H \neq 0`; its
        part of `H^1` is `\chi^H \otimes M_\chi`, so that each exponent of
        `M_\chi` comes `\dim \chi^H` times. The parts with `\chi^H \neq 0`
        are the central primitive idempotents of the orbital algebra, the
        commutant of `G` on the sheets, computed from the orbitals alone
        (see
        :func:`~surface_dynamics.misc.group_representation.orbital_idempotents`),
        in floating point.

        OUTPUT: a tuple of pairs ``(E, k)``, one per part with `\chi^H \neq
        0`: ``E`` the `N \times N` real symmetric projector on the part (a
        read-only numpy array), ``k`` the half dimension of the part in
        `H^1`, the rank on the cocycles minus the rank on the coboundaries
        (see :func:`_product_rank`). The mean over the sheets comes first,
        then the parts by image dimension and coefficients on the orbitals.

        The cache holds one projector of `N^2` floats per part, at most the
        rank of `G` on the sheets, and the half dimensions; it is computed
        once per cover and cleared by ``self._monodromy_parts.clear_cache()``,
        as the other cached methods of the cover.

        EXAMPLES:

        The torus cover of an origami of 10 squares: the mean and five other
        parts, one of them without cohomology::

            sage: from surface_dynamics import Origami, iet
            sage: o = Origami('(1,2)(3,4)(5,6)(7,8)(9,10)', '(2,3)(4,5)(6,7)(8,9)')
            sage: c = iet.Permutation('a b', 'b a').cover([o.r(), o.u()])
            sage: parts = c._monodromy_parts()
            sage: [k for _, k in parts]
            [1, 0, 1, 1, 1, 1]
            sage: [int(round(E.trace())) for E, _ in parts]
            [1, 1, 2, 2, 2, 2]
            sage: import numpy as np
            sage: np.allclose(sum(E for E, _ in parts), np.identity(10))
            True
        """
        from surface_dynamics.misc.group_representation import orbitals, orbital_idempotents
        N = int(self.degree())
        d = len(self._base)
        orb, reps = orbitals(self._permut_cover, N)
        H = _float_array(self._delta1().left_kernel().matrix())
        B = _float_array(self._delta2())
        norm_H = np.linalg.norm(H, 2)
        norm_B = np.linalg.norm(B, 2)
        identity = np.identity(d)
        parts = []
        for e in orbital_idempotents(orb, reps):
            E = e[orb]
            M = np.kron(E, identity)
            dimension = _product_rank(H, M, norm_H) - _product_rank(B, M, norm_B)
            if dimension % 2:
                raise RuntimeError("get a subspace of odd dimension %d" % dimension)
            E.flags.writeable = False
            parts.append((E, dimension // 2))
        return tuple(parts)

    @cached_method
    def _monodromy_classes(self):
        r"""
        Return the conjugacy classes of the monodromy group, in GAP's order:
        a representative of each, as the list of the images of the sheets,
        and the ratio of the size of each to the order of the group.

        The cache holds one list of `N` sheets and one ratio per class; it
        is cleared by ``self._monodromy_classes.clear_cache()``.

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: c._monodromy_classes()
            ([[0, 1, 2], [0, 2, 1], [1, 2, 0]], [1/6, 1/2, 1/3])
        """
        G = self._monodromy_gap_group()
        N = int(self.degree())
        order = G.Size().sage()
        classes = G.ConjugacyClasses()
        representatives = [[int(i) - 1 for i in libgap.ListPerm(cl.Representative(), N)]
                           for cl in classes]
        return representatives, [cl.Size().sage() / order for cl in classes]

    @cached_method
    def _monodromy_traces(self):
        r"""
        Return the character of each part of ``_monodromy_parts``, from
        the traces of its projector.

        For a representative `g` of a conjugacy class of the monodromy group
        and the projector `P` of the part of a real type `\chi`, `\mathrm{tr}(g
        P) = m \chi(g)` with `m = \dim \chi^H`, `\chi` standing for `\chi +
        \bar{\chi}` for a complex pair. The norm of the traces over the
        classes, weighted by their sizes, is `m^2` for a real or
        quaternionic `\chi` and `2 m^2` for a complex pair: `m` is its
        square root, or that of its half when it is not a square. This needs
        the conjugacy classes of the group, not its elements nor its
        character table.

        The cache holds one value per class and per part; it is cleared by
        ``self._monodromy_traces.clear_cache()``.

        OUTPUT: a tuple of pairs ``(m, values)``, one per part, ``values``
        the tuple of the floating point values of the character on the
        classes, in GAP's order

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: [(m, [round(x, 10) for x in t]) for m, t in c._monodromy_traces()]
            [(1, [1.0, 1.0, 1.0]), (1, [2.0, 0.0, -1.0])]
        """
        representatives, weights = self._monodromy_classes()
        weights = [float(w) for w in weights]
        N = int(self.degree())
        sheets = np.arange(N)
        out = []
        for E, _ in self._monodromy_parts():
            traces = [float(E[p, sheets].sum()) for p in representatives]
            norm = sum(w * t * t for w, t in zip(weights, traces))
            m = int(round(norm ** 0.5))
            if abs(norm - m * m) > 1e-6 * max(1, norm):
                m = int(round((norm / 2) ** 0.5))
                if abs(norm - 2 * m * m) > 1e-6 * max(1, norm):
                    raise RuntimeError("the traces of a part do not give a character")
            out.append((m, tuple(t / m for t in traces)))
        return tuple(out)

    @cached_method
    def _monodromy_part_characters(self):
        r"""
        Return the character of each part of ``_monodromy_parts``, as the
        real type of ``self._real_characters('monodromy')[0]`` whose values
        are its traces (see :meth:`_monodromy_traces`).

        This computes the character table of the monodromy group, whose cost
        depends on the structure of the group more than on its order.

        The cache holds one character, a tuple of one value per class, for
        each part; it is cleared by
        ``self._monodromy_part_characters.clear_cache()``.

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: c._monodromy_part_characters()
            ((1, 1, 1), (2, 0, -1))
        """
        from sage.rings.complex_double import CDF
        table = self._real_characters('monodromy')[0]
        values = [[complex(CDF(x)) for x in chi] for chi in table]
        out = []
        for _, traces in self._monodromy_traces():
            found = [chi for chi, v in zip(table, values)
                     if max(abs(a - b) for a, b in zip(v, traces)) < 1e-6]
            if len(found) != 1:
                raise RuntimeError("the traces of a part match %d characters" % len(found))
            out.append(found[0])
        return tuple(out)

    def _monodromy_key(self, character):
        r"""
        Return the index of the part of ``_monodromy_parts`` of the real
        type ``character`` of the monodromy group, matched by its traces, or
        the character of the table when its part is zero (`\chi^H = 0`).

        TESTS::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: c._monodromy_key((2, 0, -1)), c._monodromy_key((1, -1, 1))
            (1, (1, -1, 1))
            sage: c._monodromy_key((1, 1))
            Traceback (most recent call last):
            ...
            ValueError: (1, 1) is an invalid character
        """
        from sage.rings.complex_double import CDF
        character = tuple(character)
        if len(character) == len(self._monodromy_classes()[0]):
            values = [complex(CDF(x)) for x in character]
            for i, (_, traces) in enumerate(self._monodromy_traces()):
                if max(abs(a - b) for a, b in zip(values, traces)) < 1e-6:
                    return i
            table = self._real_characters('monodromy')[0]
            for chi in table:
                if chi == character:
                    return chi
        raise ValueError(f"{character} is an invalid character")

    def _monodromy_selection(self, keys):
        r"""
        Return the keys of :meth:`_monodromy_key` in the order of the
        selection: the parts (integers) in their order, then the characters
        with a zero part (tuples) in the order of the table.

        TESTS::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: c._monodromy_selection([(1, -1, 1), 1, 0])
            [0, 1, (1, -1, 1)]
        """
        parts = sorted(set(int(k) for k in keys if not isinstance(k, tuple)))
        zeros = [k for k in keys if isinstance(k, tuple)]
        return parts + [chi for chi in self._real_characters('monodromy')[0] if chi in zeros]

    def _monodromy_projectors(self, keys):
        r"""
        Return the projectors on the code space of the parts ``keys`` of
        :meth:`_monodromy_selection` and their half dimensions in `H^1`, as
        :meth:`isotypic_projectors` does.

        TESTS::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: P, dims = c._monodromy_projectors([0, (1, -1, 1)])
            sage: P.shape, dims, bool(P[1].any())
            ((2, 9, 9), [0, 0], False)
        """
        parts = self._monodromy_parts()
        d = len(self._base)
        dim = d * self.degree()
        identity = np.identity(d)
        projections = np.zeros((len(keys), dim, dim))
        dimensions = []
        for i, key in enumerate(keys):
            if isinstance(key, tuple):
                dimensions.append(0)
            else:
                E, k = parts[key]
                # symmetric: its own transpose
                projections[i, :, :] = np.kron(E, identity)
                dimensions.append(k)
        return projections, dimensions

    def _selected_characters(self, characters, group='deck'):
        r"""
        Return the list of the real characters selected by ``characters``,
        in the order of ``self._real_characters()[0]``.

        INPUT:

        - ``characters`` -- ``None`` or ``True`` for all the characters, one
          character, or a list of characters

        - ``group`` -- ``'deck'`` (default) or ``'monodromy'``; with
          ``'monodromy'`` the characters are those of the monodromy group,
          the output is the list of the indices of their parts in
          ``_monodromy_parts``, a character with a zero part standing for
          itself, in the order of :meth:`_monodromy_selection`, and ``None``
          or ``True`` select the parts with a nonzero part in `H^1`

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: from sage.all import Zmod
            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: c = p.regular_cover(Zmod(7), [2, 1, 1])
            sage: ch7 = c._real_characters()[0]
            sage: len(c._selected_characters(None))
            4
            sage: c._selected_characters(ch7[2]) == [ch7[2]]
            True
            sage: c._selected_characters([ch7[3], ch7[1]]) == [ch7[1], ch7[3]]
            True

        TESTS::

            sage: c._selected_characters((1, 2))
            Traceback (most recent call last):
            ...
            ValueError: (1, 2) is an invalid character
            sage: c._selected_characters([])
            Traceback (most recent call last):
            ...
            ValueError: no character selected

        The monodromy group of a cover of degree 3::

            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: c._selected_characters(True, 'monodromy')
            []
            sage: c._selected_characters([(1, -1, 1), (2, 0, -1)], 'monodromy')
            [1, (1, -1, 1)]
        """
        _check_isotypic_group(group)
        if group == 'monodromy' and (characters is None or characters is True):
            return [i for i, (_, k) in enumerate(self._monodromy_parts()) if k]
        if group == 'deck':
            all_characters = self._real_characters()[0]
            if characters is None or characters is True:
                return list(all_characters)
        if not isinstance(characters, (tuple, list)) or not characters:
            raise ValueError("no character selected" if isinstance(characters, (tuple, list))
                             else f"{characters} is not a character or a list of characters")
        if isinstance(characters[0], (tuple, list)):
            characters = [tuple(c) for c in characters]
        else:
            characters = [tuple(characters)]
        if group == 'monodromy':
            return self._monodromy_selection([self._monodromy_key(c) for c in characters])
        for c in characters:
            if c not in all_characters:
                raise ValueError(f"{c} is an invalid character")
        return [c for c in all_characters if c in characters]

    def _selected_characters_and_counts(self, characters, group='deck'):
        r"""
        Return the selected characters and the number of exponents asked for
        each of them.

        INPUT:

        - ``characters`` -- as in :meth:`_selected_characters`, or a dict
          ``{character: k}`` with ``k`` an integer or ``None``

        - ``group`` -- ``'deck'`` (default) or ``'monodromy'``, as in
          :meth:`_selected_characters`

        OUTPUT: a pair of lists, the characters in the order of
        ``self._real_characters()[0]`` (the output of
        :meth:`_selected_characters` with ``'monodromy'``) and their counts
        (``None`` for the dimension of the character, which is not known
        here)

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: from sage.all import Zmod
            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: c = p.regular_cover(Zmod(7), [2, 1, 1])
            sage: ch7 = c._real_characters()[0]
            sage: chars, counts = c._selected_characters_and_counts({ch7[3]: 1, ch7[1]: None})
            sage: chars == [ch7[1], ch7[3]], counts
            (True, [None, 1])
            sage: chars, counts = c._selected_characters_and_counts([ch7[3], ch7[1]])
            sage: chars == [ch7[1], ch7[3]], counts
            (True, [None, None])

        TESTS::

            sage: c._selected_characters_and_counts({})
            Traceback (most recent call last):
            ...
            ValueError: no character selected
            sage: c._selected_characters_and_counts({(1, 2): 0})
            Traceback (most recent call last):
            ...
            ValueError: (1, 2) is an invalid character

        The monodromy group::

            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: c = p.cover(['(1,2)','(1,3)','()'])
            sage: c._selected_characters_and_counts({(1, -1, 1): None, (2, 0, -1): 0}, 'monodromy')
            ([1, (1, -1, 1)], [0, None])
        """
        if not isinstance(characters, dict):
            chars = self._selected_characters(characters, group)
            return chars, [None] * len(chars)
        _check_isotypic_group(group)
        if not characters:
            raise ValueError("no character selected")
        counts = {}
        for chi, k in characters.items():
            if not isinstance(chi, (tuple, list)):
                raise ValueError(f"{chi} is an invalid character")
            if group == 'monodromy':
                counts[self._monodromy_key(chi)] = k
            else:
                counts[tuple(chi)] = k
        if group == 'monodromy':
            chars = self._monodromy_selection(list(counts))
        else:
            chars = self._selected_characters([[*chi] for chi in counts])
        return chars, [counts[chi] for chi in chars]

    def isotypic_projectors(self, characters=None, floating_point=True, isotypic_group='deck'):
        r"""
        Return the list of projectors on isotypical components in the canonical basis
        as well as the half ranks of the projection in absolute homology.

        INPUT:

        - ``characters`` - (default ``None``), ``None`` to compute the projectors for
          all characters, one character or a list of characters to return only the
          projectors for these characters. The projectors come in the order of the
          characters of the group, whatever the order of ``characters``.

        - ``floating_point`` - (default ``True``) if set to ``True`` then all computations are
          performed over floating point numbers. Otherwise, exact cyclotomic elements are kept
          until the very last steps of the computation.

        - ``isotypic_group`` -- ``'deck'`` (default) or ``'monodromy'``, the
          group whose real characters split the code space.

          With ``'deck'``, the automorphism group of the cover (its deck
          group): the characters are those of ``self._real_characters()[0]``,
          and ``None`` gives all of them, including those whose part of
          `H^1` is zero.

          With ``'monodromy'``, the monodromy group `G` acting on the sheets,
          `H` the stabilizer of a sheet: the part of a real type `\chi` of `G`
          in `H^1` is `\chi^H \otimes M_\chi`, so that each exponent of
          `M_\chi` comes `\dim \chi^H` times, and it is zero when `\chi^H =
          0`. On a regular cover the parts are those of the deck group; on
          another cover they split them further. The parts are the central
          idempotents of the commutant of `G` on the sheets, computed in
          floating point from the orbits of `G` on the pairs of sheets,
          never from the elements of `G` nor from its character table (see
          ``_monodromy_parts``); ``floating_point=False`` is refused.
          ``None`` gives the parts with a nonzero part in `H^1`, the mean
          over the sheets first, then in the order of
          ``_monodromy_parts``; a character of `G` (a tuple of its values
          on the conjugacy classes of `G` in GAP's order, a complex pair
          given as `\chi + \bar{\chi}`, as in
          ``self._real_characters('monodromy')[0]``) is matched against the
          traces of the parts, which needs the conjugacy classes of `G`;
          one that matches no part is looked up in the character table of
          `G`, and gives a zero projector if it is a real type, with
          `\chi^H = 0`. The cost of the classes and of the table depends on
          the structure of `G` more than on its order, and no bound is put
          on it. The default stays ``'deck'``, since the characters given by
          the callers are those of the deck group.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.Permutation('a b', 'b a')
            sage: Q = QuaternionGroup()
            sage: a,b = Q.gens()
            sage: pp = p.regular_cover(Q, [a, b])
            sage: X = pp.isotypic_projectors()
            sage: X[0][0]
            array([[0.125, 0.   , 0.125, 0.   , 0.125, 0.   , 0.125, 0.   , 0.125,
                    0.   , 0.125, 0.   , 0.125, 0.   , 0.125, 0.   ],
                   [0.   , 0.125, 0.   , 0.125, 0.   , 0.125, 0.   , 0.125, 0.   ,
                    0.125, 0.   , 0.125, 0.   , 0.125, 0.   , 0.125],
            ...
                    [0.   , 0.125, 0.   , 0.125, 0.   , 0.125, 0.   , 0.125, 0.   ,
                     0.125, 0.   , 0.125, 0.   , 0.125, 0.   , 0.125]])
            sage: import numpy as np
            sage: Y = pp.isotypic_projectors(floating_point=False)
            sage: np.allclose(X[0], Y[0])
            True

            sage: X[1] == [1, 0, 0, 0, 2]
            True
            sage: bool(sum(X[1]) == pp.genus())
            True

        TESTS::

            sage: from surface_dynamics import iet
            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: def cyclic(n,a):
            ....:     return [(i+a)%n + 1 for i in range(n)]
            sage: def cyclic_cover(n, a, b, c):
            ....:     return p.cover([cyclic(n,c), cyclic(n,a), cyclic(n, b)])
            sage: def cyclic_cover_regular(n, a, b, c):
            ....:     return p.regular_cover(Zmod(n), [c, a, b])

            sage: for dat, ans in [((7,1,1,2), [0,2,2,2]),
            ....:                  ((7,1,3,3), [0,1,1,1]),
            ....:                  ((8,1,2,4), [0,0,1,2,2])]:
            ....:     c1 = cyclic_cover(*dat)
            ....:     c2 = cyclic_cover_regular(*dat)
            ....:     assert sorted(c1.isotypic_projectors(floating_point=True)[1]) == ans
            ....:     assert sorted(c1.isotypic_projectors(floating_point=False)[1]) == ans
            ....:     assert sorted(c2.isotypic_projectors(floating_point=True)[1]) == ans
            ....:     assert sorted(c2.isotypic_projectors(floating_point=False)[1]) == ans
            ....:     assert c1.genus() == sum(ans)

        The monodromy group of the torus cover of an origami with 10 squares,
        of order 20, splits the two parts of the deck group, of order 2::

            sage: o = Origami('(1,2)(3,4)(5,6)(7,8)(9,10)', '(2,3)(4,5)(6,7)(8,9)')
            sage: c = iet.Permutation('a b', 'b a').cover([o.r(), o.u()])
            sage: c.isotypic_projectors()[1]
            [3, 2]
            sage: P, dims = c.isotypic_projectors(isotypic_group='monodromy')
            sage: dims
            [1, 1, 1, 1, 1]
            sage: D = c.isotypic_projectors()[0]
            sage: A, dims = c._monodromy_projectors(list(range(6)))
            sage: dims
            [1, 0, 1, 1, 1, 1]
            sage: [[i for i in range(6) if np.allclose(D[j] @ A[i], A[i])] for j in range(2)]
            [[0, 2, 4], [1, 3, 5]]
            sage: all(np.allclose(D[j], sum(A[i] for i in s))
            ....:     for j, s in enumerate([[0, 2, 4], [1, 3, 5]]))
            True

        TESTS::

            sage: c.isotypic_projectors(isotypic_group='monodromy', floating_point=False)
            Traceback (most recent call last):
            ...
            ValueError: the parts of the monodromy group are computed in floating point: floating_point=False needs isotypic_group='deck'
            sage: c.isotypic_projectors(c._real_characters()[0][0], isotypic_group='monodromy')
            Traceback (most recent call last):
            ...
            ValueError: (1, 1) is an invalid character
            sage: c.isotypic_projectors(isotypic_group='Monodromy')
            Traceback (most recent call last):
            ...
            ValueError: isotypic_group must be 'deck' or 'monodromy', not 'Monodromy'
        """
        _check_isotypic_group(isotypic_group)
        if isotypic_group == 'monodromy':
            if not floating_point:
                raise ValueError("the parts of the monodromy group are computed in floating point: "
                                 "floating_point=False needs isotypic_group='deck'")
            return self._monodromy_projectors(self._selected_characters(characters, 'monodromy'))

        characters = self._selected_characters(characters)
        all_characters = self._real_characters()[0]

        nc = len(characters)
        na = len(all_characters)
        dim = len(self._base) * self.degree()
        projections = np.zeros((nc, dim, dim))
        dimensions = list(range(nc))
        ii = 0

        H = self._delta1().left_kernel().matrix()
        B = self._delta2()
        if floating_point:
            H_float = _float_array(H)
            B_float = _float_array(B)
            norm_H = np.linalg.norm(H_float, 2)
            norm_B = np.linalg.norm(B_float, 2)
        for i_char in range(na):
            if all_characters[i_char] not in characters:
                continue

            if floating_point:
                M = self.isotypic_projection_matrix(i_char, floating_point=True)
                dimension = _product_rank(H_float, M, norm_H) - _product_rank(B_float, M, norm_B)
            else:
                M = self.isotypic_projection_matrix(i_char, floating_point=False)
                dimension = (H*M).rank() - (B*M).rank()

            if dimension % 2:
                raise RuntimeError("get a subspace of odd dimension\n" +
                                   "  i_char = {}\n".format(i_char) +
                                   "  dim    = {}".format(dimension))
            dimensions[ii] = dimension//2

            if floating_point:
                projections[ii,:,:] = np.real_if_close(np.matrix.transpose(M))
            else:
                for i in range(dim):
                    for j in range(dim):
                        projections[ii, i, j] = float(M[j][i])

            ii += 1

        return projections, dimensions

    def _lyapunov_raw_arguments(self):
        r"""
        Return the triple ``(gp, k, twin)`` of the arguments of
        ``surface_dynamics.interval_exchanges.lyapunov_exponents._lyapunov_exponents_H_plus_cover_raw``
        that describe the base: the labels of the two lines as integers, the
        length of the top line and the position of the twin of each
        interval. The sheet permutations are ``self._permut_cover``.

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: c = iet.Permutation('a b', 'b a').cover(['(1,2)', '(1,3)'])
            sage: c._lyapunov_raw_arguments()
            ([0, 1, 1, 0], 2, [3, 2, 1, 0])
            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: p.cover([[0], [0], [0]], as_tuple=True)._lyapunov_raw_arguments()
            ([2, 0, 0, 1, 1, 2], 3, [5, 2, 1, 4, 3, 0])
        """
        n = len(self)
        k = int(len(self[0]))
        gp = list(range(2 * n))
        twin = list(range(2 * n))
        base_twin = self._base.twin_list()
        rank = self._base.alphabet().rank
        for i in range(2):
            for j, a in enumerate(self._base[i]):
                gp[i * k + j] = rank(a)
                ii, jj = base_twin[i][j]
                twin[i * k + j] = ii * k + jj
        return gp, k, twin

    def lyapunov_exponents_H_plus(self, nb_vectors=None, nb_experiments=10,
                                  nb_iterations=None, output_file=None,
                                  return_speed=False,
                                  isotypic_decomposition=False,
                                  return_char=False, verbose=False,
                                  floating_point=True, seed=None,
                                  return_error=False, teichmueller_time=None,
                                  orthogonalization_time=None,
                                  orthogonalization='auto',
                                  return_covariance=False, zero_test=False,
                                  isotypic_group='deck'):
        r"""
        Compute the H^+ Lyapunov exponents in the covering locus.

        This method calls a C-library that performs renormalization (i.e. Rauzy
        induction and orthogonalization of vectors under the Kontsevich-Zorich
        cocycle). The computation might be significantly faster if
        ``nb_vectors=1`` (or if it is not provided but genus is 1) as in this
        case no orthogonalization is needed.

        INPUT:

         - ``nb_vectors`` -- the number of exponents to compute. The number of
           vectors must not exceed the dimension of the space! It can not be
           given with ``isotypic_decomposition``: give the number of exponents
           of each character as the values of a dict.

         - ``nb_experiments`` -- the number of experiments to perform (default
           10). The exponents are the ratios of the sums over the experiments
           of the logarithm of the norm growth to the Teichmüller time (a mean
           of the exponents of the experiments weighted by their Teichmüller
           time), and an error (see ``return_error``) needs at least two
           experiments.

         - ``nb_iterations`` -- a positive integer or ``None`` (default);
           with ``teichmueller_time``, the maximal number of Zorich steps
           (each a maximal run of Rauzy steps with the same winner) of each
           experiment, an experiment that reaches it first being left out
           with a warning. Alone it is deprecated: each experiment then runs
           ``nb_iterations`` Zorich steps, whose Teichmüller time depends on
           the stratum, and a ``DeprecationWarning`` is issued.

         - ``output_file`` -- if provided (as a file object or a string) output
           the additional information in the given file rather than on the
           standard output.

         - ``return_speed`` -- whether or not return the lyapunov exponents list
           in a pair with the speed of the geodesic: the Teichmüller time per
           Zorich step, the total time over the total number of Zorich steps.
           It converges as the run grows, the invariant measure of the Zorich
           induction being finite (the Teichmüller time per Rauzy step would
           tend to 0, the invariant measure of the Rauzy induction being
           infinite).

         - ``isotypic_decomposition`` -- either ``True`` for all the real
           characters, or one character or a list of characters (as in
           ``self._real_characters()[0]``), or a dict ``{character: k}``. The
           keys of the dict select the characters and a value is ``None``
           (the exponents of the dimension of the character) or an integer `k`
           between `0` and the dimension, the number of exponents returned for
           that character, counted with their repetitions: the exponents of a
           character of dimension `d > 1` may repeat. The result is a list
           with one list of exponents per character, in the order of the
           characters of the group.

         - ``return_char`` -- whether or not return the character corresponding to
           the isotypic component.

         - ``verbose`` -- if ``True`` provide additional information rather than
           returning only the Lyapunov exponents (i.e. elapsed time, confidence
           intervals, ...)

         - ``floating_point`` -- whether the isotypic projectors are computed
           with floating point numbers (default) or exactly and then
           converted

         - ``seed`` -- an integer between 0 and `2^{64} - 1`, or ``None``
           (default) to draw one from the random state of Sage; the same seed
           gives the same output

         - ``return_error`` -- whether to return the errors of the exponents
           (default ``False``). The error of an exponent is the standard error
           of the ratio of the sums over the `n` experiments left in it,
           given by the delta method (see
           :func:`~surface_dynamics.misc.statistics.ratio_and_standard_error`);
           with experiments of the same Teichmüller time the exponent is the
           mean of their values and the error is `s / \sqrt{n}` where `s` is
           their sample standard deviation. It is ``nan`` when `n = 1`. The
           experiments are independent, and the fluctuations of an experiment
           are of order `T^{-1/2}` in the Teichmüller time `T` of its orbit
           piece. The error does not account for the bias of a finite orbit
           piece: a ``RuntimeWarning`` names the exponents whose estimates
           from the full run and from its half differ beyond their
           statistical error. The exponent equal to 1 by the normalization
           is not tested: on an Abelian base it is the first exponent, or
           the first one of the trivial character or of the mean part of
           the monodromy group. With
           ``True`` the output is the pair ``(exponents, errors)``, where
           ``errors`` has the shape of ``exponents`` (a list of lists with
           ``isotypic_decomposition``, the same pairs with the characters
           with ``return_char``), and with ``return_speed`` too it is
           ``(speed, exponents, errors)``.

         - ``return_covariance`` -- whether to return the covariance matrix of
           the mean exponents (default ``False``), a square matrix over
           ``RDF`` with one row per exponent returned, in the order of the
           flattened ``exponents`` (the exponents of each character in the
           order of the characters). It is computed by the delta method (see
           :func:`~surface_dynamics.misc.statistics.ratio_covariance`), also
           with ``return_error``: its diagonal is the square of the errors.
           The error of a linear combination `\sum_i v_i \lambda_i` of the
           exponents, as a partial sum or a sum over characters, is
           ``sqrt(v * C * v)`` for the matrix ``C``: the errors alone do not
           give it, since the exponents of one experiment are correlated. The
           speed has no covariance. The outputs are, in this order, the speed
           (``return_speed``), the exponents, the errors (``return_error``),
           the covariance and the zero test (``zero_test``), one value alone
           being returned bare and several as a tuple. The covariance has no
           row for a tested exponent.

         - ``zero_test`` -- whether to test that the exponents after the
           first ``nb_vectors`` are zero (default ``False``). With ``True``
           the caller states that the `k` exponents returned, `k` being
           ``nb_vectors``, are positive and all the next ones zero. The run
           follows `k + 1` vectors; the exponents, errors, covariance and
           bias warning stay on the first `k`, and the exponent `k + 1` is
           tested. The logarithm of its norm grows like `T^\alpha` between
           the half run and the full run, with `\alpha` about 1 for a
           positive exponent; a norm growing like a power of `T` gives a
           reference value below 1 (see
           :class:`~surface_dynamics.misc.statistics.ZeroTest`). A
           ``RuntimeWarning`` is issued when `\alpha` exceeds the reference
           beyond its statistical error. The test is returned last, as a
           :class:`~surface_dynamics.misc.statistics.ZeroTest`. ``nb_vectors``
           must then be less than the genus, which bounds the number of
           positive exponents (``0`` is allowed and tests the first
           exponent); without ``zero_test`` it may reach the dimension of
           the space.

           With ``isotypic_decomposition``, the test applies to characters
           whose number `k` of exponents is below their dimension. With
           ``True`` it is made on every selected character whose `k` is an
           integer below its dimension (a ``ValueError`` if there is none);
           with one character or a collection (set, list, tuple) of
           characters it is made on those alone, which must be selected and
           have such a `k` (``None`` stands for the dimension, which leaves
           no exponent to test). A tested character follows `k + 1` vectors in
           its component, and the exponent `k + 1` of the character is tested;
           the first `k` stay the only ones in the exponents, errors,
           covariance and bias warning. The test is one-sided: it checks that
           the exponent `k + 1` is zero, not that the exponent `k` is
           positive, and `k` counts the repetitions of the exponents. The
           tested exponent is never a negative one: the first ``dimension``
           exponents of a component are its non-negative ones, its spectrum
           being symmetric, and the extra relative directions of the code
           space have exponent zero. The tests come last in the output, after
           the covariance, as a list with one entry per selected character, in
           the order of the exponents: a
           :class:`~surface_dynamics.misc.statistics.ZeroTest`, or ``None``
           for a character not tested (pairs ``(test, character)`` with
           ``return_char``). Without ``isotypic_decomposition``, ``zero_test``
           must be ``True`` or ``False``.

         - ``teichmueller_time`` -- a positive real number or ``None``
           (default); the Teichmüller time of each experiment, which stops at
           the first Rauzy step at which it reaches it. The fluctuations of an
           experiment are of order `T^{-1/2}` and the Teichmüller time of a
           Rauzy step depends on the stratum, so that a given time gives a
           comparable precision on every stratum. ``nb_iterations`` is then a
           cap: an experiment that reaches it first is left out with a
           warning. With both counts ``None``, the default time: a
           deterministic function of the input (the number of letters, the
           degree of the cover, the number of vectors and of characters, and
           ``nb_experiments``), the same on every machine, so that a seed
           gives the same output everywhere.

         - ``orthogonalization_time`` -- a non-negative finite real number,
           or ``None`` (default) for the default interval; the vectors are
           orthogonalized only once the Teichmüller time has grown by this
           amount (0: at every step). The default is 16 when the vectors
           carry the non-negative exponents only (at most the genus, or the
           dimensions of the characters), and 4 beyond, where the negative
           exponents widen the gap between the exponents carried and lose
           their accuracy sooner; it is 4 too on a cover of degree at least 2
           without ``isotypic_decomposition``, which may carry two close exponents
           (one of the base pulled back beside one of the cover) whose split a
           long interval biases beyond the error. See
           ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``
           for its cost and accuracy.

         - ``orthogonalization`` -- (default: ``'auto'``) the method that
           orthonormalizes the vectors (those of each character with
           ``isotypic_decomposition``): ``'gram-schmidt'``, the classical
           Gram-Schmidt process, whose loss of orthogonality grows with twice
           the exponent of that of an LQ factorization; ``'householder'``, a
           Householder LQ factorization written in C; ``'lapack'``, that of
           LAPACK; or ``'auto'``, ``'householder'`` for at most 22 vectors
           and ``'lapack'`` above; see
           ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``.
           A single vector without ``isotypic_decomposition`` is never
           orthogonalized and ignores it.

         - ``isotypic_group`` -- ``'deck'`` (default) or ``'monodromy'``, the
           group whose real characters ``isotypic_decomposition`` reads (see
           :meth:`isotypic_projectors`). Without ``isotypic_decomposition``
           it has no effect, the run having no projection.

           With ``'deck'``, the automorphism group of the cover: ``True``
           selects all its real characters, those without exponent included
           (an empty list each), and the labels of the warnings and of the
           verbose output read ``theta_j of char_i``, ``i`` the index of the
           character in ``self._real_characters()[0]``.

           With ``'monodromy'``, the monodromy group `G` acting on the
           sheets, `H` the stabilizer of a sheet: the part of a real type
           `\chi` of `G` carries the exponents of a space `M_\chi`, each
           `\dim \chi^H` times, and no exponent when `\chi^H = 0`. On a
           regular cover these are the parts of the deck group; on another
           cover they split them further, a part of `\chi^H \neq 0` that
           carries no exponent being possible. ``True`` selects the parts
           with exponents, the mean over the sheets (whose first exponent is
           1) first, then in the order of the parts (see
           ``_monodromy_parts``), without a character table. The
           characters, in ``isotypic_decomposition``, in ``zero_test`` and
           returned by ``return_char``, are tuples of values on the
           conjugacy classes of `G` in GAP's order, a complex pair given as
           `\chi + \bar{\chi}`, as in ``self._real_characters('monodromy')[0]``;
           the number of exponents of a dict counts their repetitions. A
           character is matched against the traces of the parts, which needs
           the conjugacy classes of `G`; one that matches no part is looked
           up in the character table, and gives an empty list if `\chi^H =
           0` (after the parts in the output), or a ``ValueError``.
           ``return_char`` computes the character table of `G`. The cost of
           the classes and of the table depends on the structure of `G` more
           than on its order, and no bound is put on it. The parts are
           computed in floating point: ``floating_point=False`` is refused.
           The labels read ``theta_j of part_i``, ``i`` the index of the part
           in its order.

           The default stays ``'deck'``, since the characters given by the
           callers are those of the deck group, which ``'monodromy'`` would
           read as characters of another group.

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: c = iet.Permutation([1,2,3],[3,2,1]).cover([[0]]*3, as_tuple=True)
            sage: exponents, errors = c.lyapunov_exponents_H_plus(nb_experiments=4,
            ....:      teichmueller_time=700, seed=1, return_error=True)
            sage: exponents, errors  # random
            ([1.0185], [0.0227])
            sage: len(errors) == len(exponents)
            True
            sage: all(e > 0 for e in errors)
            True

        Each experiment stopped at a Teichmüller time, ``nb_iterations``
        being a cap::

            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: c = p.regular_cover(Zmod(7), [2, 1, 1])
            sage: lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=True, nb_experiments=2,
            ....:                                    nb_iterations=2**14, teichmueller_time=100, seed=1)
            sage: [len(x) for x in lexp]
            [0, 2, 2, 2]
            sage: lexp  # random
            [[], [0.301, 0.288], [0.556, 0.546], [0.264, 0.255]]
            sage: c.lyapunov_exponents_H_plus(nb_experiments=2, nb_iterations=2**10,
            ....:                             teichmueller_time=10**6)
            Traceback (most recent call last):
            ...
            RuntimeError: all 2 experiments are left out: 0 failed (non-finite value or tie of two lengths) and 2 reached nb_iterations before teichmueller_time; raise nb_iterations

            sage: q = Stratum([1,1,-1,-1], k=2).one_component()
            sage: q.lyapunov_exponents_H_plus(teichmueller_time=190000)  # abs tol 0.1
            [0.666666]
            sage: p = q.permutation_representative(reduced=False).orientation_cover()
            sage: c = p.lyapunov_exponents_H_plus(isotypic_decomposition=True, teichmueller_time=24000)[0]
            sage: c[0]  # abs tol 0.1
            1.000000

            sage: p = iet.GeneralizedPermutation('e a a', 'b b c c d d e')
            sage: p.stratum()
            Q_0(1, -1^5)
            sage: p.alphabet()
            {'e', 'a', 'b', 'c', 'd'}
            sage: c = p.cover(['()', '(1,2)', '()', '(1,2)', '(1,2)'])
            sage: c.stratum(fake_zeros=True)
            Q_1(1^2, 0^4, -1^2)
            sage: c.lyapunov_exponents_H_plus(teichmueller_time=190000)  # abs tol 0.1
            [0.666666]

        Some cyclic covers (see [EskKonZor11]_ for the formulas)::

            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: def cyclic(n,a):
            ....:     return [(i+a)%n + 1 for i in range(n)]
            sage: def cyclic_cover(n, a, b, c):
            ....:     return p.cover([cyclic(n,c), cyclic(n,a), cyclic(n, b)])
            sage: def cyclic_cover_regular(n, a, b, c):
            ....:     G = groups.misc.MultiplicativeAbelian([n])
            ....:     x, = G.gens()
            ....:     return p.regular_cover(G, [x**c, x**a, x**b])

            sage: c = cyclic_cover(7,1,1,2)
            sage: lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=True)  # long time
            sage: lexp  # long time  # abs tol 0.1
            [[],
             [0.2857, 0.2857],
             [0.5714, 0.5714],
             [0.2857, 0.2857]]

            sage: c = cyclic_cover(7, 1, 2, 3)
            sage: lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=True, return_char=True, teichmueller_time=45000)
            sage: lexp[0]
            ([], (1, 1, 1, 1, 1, 1, 1))
            sage: lexp[1][0]  # abs tol 0.1
            [0.2857, 0.2857]
            sage: lexp[1][1]
            (2, E(7) + E(7)^6, ..., E(7) + E(7)^6)
            sage: lexp[2][0]  # abs tol 0.1
            [0.2857, 0.2857]
            sage: lexp[2][1]
            (2, E(7)^2 + E(7)^5, ...,  E(7)^2 + E(7)^5)
            sage: lexp[3][0]  # abs tol 0.1
            [0.5714, 0.5714]
            sage: lexp[3][1]
            (2, E(7)^3 + E(7)^4, ..., E(7)^3 + E(7)^4)

        The Eierlegendewollmilchsau as a quaternionic cover of the once
        punctured torus::

            sage: q = iet.Permutation('a b', 'b a')
            sage: Q = QuaternionGroup()
            sage: a,b = Q.gens()
            sage: c = q.cover([a, b])
            sage: c.lyapunov_exponents_H_plus(nb_vectors=1, teichmueller_time=76000, seed=1)  # abs tol 0.05
            [1.0]

        Its exponents after the first one are zero::

            sage: exponents, t = c.lyapunov_exponents_H_plus(nb_vectors=1, zero_test=True,
            ....:                   nb_experiments=10, teichmueller_time=1000, seed=1)
            sage: exponents, t  # random
            ([1.0...], ZeroTest(alpha=0.1782, error=0.0783, reference=0.1525))
            sage: t.alpha - t.reference < 4 * t.error
            True

        The zero test of a character: the trivial character (of dimension 1)
        has the exponent 1, and the quaternionic one (of dimension 2) has no
        positive exponent, so that the test starts from its first exponent::

            sage: chars = c._real_characters()[0]
            sage: exponents, tests = c.lyapunov_exponents_H_plus(
            ....:     isotypic_decomposition={chars[0]: None, chars[4]: 0}, zero_test={chars[4]},
            ....:     nb_experiments=10, teichmueller_time=1000, seed=1)
            sage: exponents, tests  # random
            ([[1.0...], []], [None, ZeroTest(alpha=0.1583, error=0.3153, reference=0.1525)])
            sage: t = tests[1]
            sage: t.alpha - t.reference < 4 * t.error
            True
            sage: exponents, tests = c.lyapunov_exponents_H_plus(
            ....:     isotypic_decomposition={chars[0]: None, chars[4]: 0}, zero_test={chars[4]},
            ....:     nb_experiments=10, teichmueller_time=1000, seed=1, return_char=True)
            sage: [chi for _, chi in tests] == [chars[0], chars[4]]
            True
            sage: [z is None for z, _ in tests]
            [True, False]

        A positive exponent is rejected by the test::

            sage: c = cyclic_cover(7, 1, 1, 2)
            sage: ch = c._real_characters()[0]
            sage: exponents, t = c.lyapunov_exponents_H_plus(isotypic_decomposition={ch[1]: 0},
            ....:                   zero_test=True, teichmueller_time=200, seed=1)
            doctest:warning
            ...
            RuntimeWarning: the exponent theta_1 of char_1 does not look like zero: ...
            sage: exponents, t = c.lyapunov_exponents_H_plus(isotypic_decomposition={ch[1]: 1},
            ....:                   zero_test=True, teichmueller_time=200, seed=1)
            doctest:warning
            ...
            RuntimeWarning: the exponent theta_2 of char_1 does not look like zero: ...: raise the number of exponents of char_1 in isotypic_decomposition

        The torus cover of an origami with 10 squares, of genus 5: its deck
        group, of order 2, splits its exponents `1, 0.8, 0.6, 0.4, 0.2` in
        two parts, and its monodromy group, of order 20, in five parts of one
        exponent each::

            sage: o = Origami('(1,2)(3,4)(5,6)(7,8)(9,10)', '(2,3)(4,5)(6,7)(8,9)')
            sage: c = iet.Permutation('a b', 'b a').cover([o.r(), o.u()])
            sage: lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=True,
            ....:          teichmueller_time=200, nb_experiments=2, seed=42)
            sage: lexp  # abs tol 0.1
            [[1.0, 0.6, 0.2], [0.8, 0.4]]
            sage: lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=True,
            ....:          isotypic_group='monodromy', teichmueller_time=200,
            ....:          nb_experiments=2, seed=42)
            sage: lexp  # abs tol 0.1
            [[1.0], [0.2], [0.4], [0.6], [0.8]]

        The characters of the parts are those of the monodromy group, with
        its 8 conjugacy classes; one with `\chi^H = 0` has no exponent::

            sage: lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=True,
            ....:          isotypic_group='monodromy', return_char=True,
            ....:          teichmueller_time=200, nb_experiments=2, seed=42)
            sage: chars = [chi for _, chi in lexp]
            sage: [chi[0] for chi in chars]
            [1, 2, 2, 2, 2]
            sage: all(chi in c._real_characters('monodromy')[0] for chi in chars)
            True
            sage: chi = lexp[1][1]
            sage: chi
            (2, ...)
            sage: zeros = [chi for chi in c._real_characters('monodromy')[0]
            ....:          if not c.isotypic_projectors(chi, isotypic_group='monodromy')[0].any()]
            sage: len(zeros)
            2
            sage: lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition={chi: None, zeros[0]: None},
            ....:     isotypic_group='monodromy', teichmueller_time=200, nb_experiments=2, seed=42)
            sage: lexp  # abs tol 0.1
            [[0.2], []]

        The zero test of a part, named by its index in the order of the
        parts::

            sage: exponents, t = c.lyapunov_exponents_H_plus(isotypic_decomposition={chi: 0},
            ....:     isotypic_group='monodromy', zero_test=True, teichmueller_time=200, seed=1)
            doctest:warning
            ...
            RuntimeWarning: the exponent theta_1 of part_2 does not look like zero: ...: raise the number of exponents of part_2 in isotypic_decomposition

        TESTS:

        The group of the characters::

            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition=True, isotypic_group='deck_group')
            Traceback (most recent call last):
            ...
            ValueError: isotypic_group must be 'deck' or 'monodromy', not 'deck_group'
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition=c._real_characters()[0][1],
            ....:                             isotypic_group='monodromy')
            Traceback (most recent call last):
            ...
            ValueError: (1, -1) is an invalid character
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition=True, isotypic_group='monodromy',
            ....:                             floating_point=False)
            Traceback (most recent call last):
            ...
            ValueError: the parts of the monodromy group are computed in floating point: floating_point=False needs isotypic_group='deck'

        The characters and the exponents are numbered the same way in the
        verbose output, whatever the selection::

            sage: q = iet.Permutation('a b', 'b a')
            sage: a, b = QuaternionGroup().gens()
            sage: c = q.cover([a, b])
            sage: chars = c._real_characters()[0]
            sage: r = c.lyapunov_exponents_H_plus(isotypic_decomposition={chars[0]: None, chars[4]: 1},
            ....:                                 nb_experiments=4, teichmueller_time=200, seed=1,
            ....:                                 verbose=True)
            Stratum: ...
            sample of 4 experiments
            ...
            ##### char_0 #####
            ...
            theta_1 of char_0          : ...
            theta_1 of char_0 gap (full - half): ...
            ...
            ##### char_4 #####
            ...
            theta_1 of char_4          : ...
            theta_1 of char_4 gap (full - half): ...
            ...

        The same seed gives the same output::

            sage: c = iet.Permutation([1,2,3],[3,2,1]).cover([[0]]*3, as_tuple=True)
            sage: a = c.lyapunov_exponents_H_plus(nb_experiments=2, teichmueller_time=700, seed=3)
            sage: b = c.lyapunov_exponents_H_plus(nb_experiments=2, teichmueller_time=700, seed=3)
            sage: a == b
            True

        The errors with a single experiment are not defined, and the speed
        comes without error. ``nb_iterations`` alone, a number of Zorich
        steps, is deprecated::

            sage: import math
            sage: _, errors = c.lyapunov_exponents_H_plus(nb_experiments=1, nb_iterations=2**10,
            ....:                                         seed=1, return_error=True)
            doctest:warning
            ...
            DeprecationWarning: nb_iterations without teichmueller_time is deprecated: nb_iterations counts Zorich steps, whose Teichmüller time depends on the stratum; give teichmueller_time, of which nb_iterations is then a cap on the Zorich steps
            sage: all(math.isnan(e) for e in errors)
            True
            sage: r = c.lyapunov_exponents_H_plus(nb_experiments=4, teichmueller_time=700, seed=1,
            ....:                                 return_speed=True, return_error=True)
            sage: len(r)
            3
            sage: r[0] > 0 and len(r[1]) == len(r[2])
            True

        The covariance gives the error of a sum of exponents::

            sage: p = iet.Permutation('a b c d', 'd c b a')
            sage: c2 = p.cover([[0]] * 4, as_tuple=True)
            sage: exponents, C = c2.lyapunov_exponents_H_plus(nb_experiments=10,
            ....:                   teichmueller_time=7900, seed=1, return_covariance=True)
            sage: v = vector(RDF, [1, 1])
            sage: sum(exponents), sqrt(v * C * v)  # random
            (1.3239178319255103, 0.0096607003717916...)
            sage: _, errors = c2.lyapunov_exponents_H_plus(nb_experiments=10,
            ....:                   teichmueller_time=7900, seed=1, return_error=True)
            sage: C.nrows() == len(exponents)
            True
            sage: all(abs(C[i, i] - errors[i]**2) <= 1e-12 * errors[i]**2 for i in range(2))
            True

        With the characters, the rows follow the characters::

            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: c7 = p.regular_cover(Zmod(7), [2, 1, 1])
            sage: exponents, C = c7.lyapunov_exponents_H_plus(isotypic_decomposition=True,
            ....:                   nb_experiments=4, teichmueller_time=2800, seed=1,
            ....:                   return_covariance=True)
            sage: [len(x) for x in exponents]
            [0, 2, 2, 2]
            sage: C.dimensions()
            (6, 6)

        More vectors than the dimension::

            sage: c.lyapunov_exponents_H_plus(nb_vectors=4)
            Traceback (most recent call last):
            ...
            ValueError: the number of vectors (=4) must be between 1 and the dimension n * degree = 3

        A single character of dimension 1::

            sage: q = Stratum([1,1,-1,-1], k=2).unique_component()
            sage: p = q.permutation_representative(reduced=False).orientation_cover()
            sage: p._real_characters()[0]
            [(1, -1), (1, 1)]
            sage: p.lyapunov_exponents_H_plus(isotypic_decomposition=(1, 1), nb_experiments=2, teichmueller_time=6000, seed=0)  # abs tol 0.1
            [[0.667]]

        A character of dimension 0 alone and a list of characters::

            sage: p = iet.GeneralizedPermutation('c a a', 'b b c', alphabet='abc')
            sage: c = p.regular_cover(Zmod(7), [2, 1, 1])
            sage: ch7 = c._real_characters()[0]
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition=ch7[0], nb_experiments=1, teichmueller_time=2800)
            [[]]
            sage: r = c.lyapunov_exponents_H_plus(isotypic_decomposition=ch7[0], return_speed=True,
            ....:                                 nb_experiments=1, teichmueller_time=2800)
            sage: r[1]
            [[]]
            sage: r = c.lyapunov_exponents_H_plus(isotypic_decomposition=[ch7[3], ch7[1]], return_char=True,
            ....:                                 nb_experiments=1, teichmueller_time=2800)
            sage: [chi for _, chi in r] == [ch7[1], ch7[3]]
            True

        The errors keep the shape of the exponents with the characters::

            sage: exponents, errors = c.lyapunov_exponents_H_plus(isotypic_decomposition=True,
            ....:                                                 nb_experiments=2, teichmueller_time=2800,
            ....:                                                 return_error=True)
            sage: [len(x) for x in errors] == [len(x) for x in exponents]
            True
            sage: exponents, errors = c.lyapunov_exponents_H_plus(isotypic_decomposition=True,
            ....:                                                 return_char=True, nb_experiments=2,
            ....:                                                 teichmueller_time=2800, return_error=True)
            sage: [chi for _, chi in errors] == [chi for _, chi in exponents]
            True
            sage: [len(x) for x, _ in errors] == [len(x) for x, _ in exponents]
            True

        An empty list of characters is an error, not a computation without
        decomposition::

            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition=[])
            Traceback (most recent call last):
            ...
            ValueError: no character selected

        The number of vectors can not be given with the characters::

            sage: p = q.permutation_representative(reduced=False).orientation_cover()
            sage: p.lyapunov_exponents_H_plus(nb_vectors=1, isotypic_decomposition=True)
            Traceback (most recent call last):
            ...
            ValueError: nb_vectors can not be given with isotypic_decomposition: give the number of exponents of each character as the values of a dict
            sage: p.lyapunov_exponents_H_plus(nb_vectors=1, isotypic_decomposition={(1, 1): None})
            Traceback (most recent call last):
            ...
            ValueError: nb_vectors can not be given with isotypic_decomposition: give the number of exponents of each character as the values of a dict

        The zero test needs an exponent after the first ``nb_vectors``, and
        has no error with a single experiment::

            sage: p = iet.Permutation('a b', 'b a')
            sage: Q = QuaternionGroup()
            sage: c = p.cover(list(Q.gens()))
            sage: c.lyapunov_exponents_H_plus(nb_vectors=3, zero_test=True)
            Traceback (most recent call last):
            ...
            ValueError: zero_test needs an exponent after the first nb_vectors (=3): the number of vectors must be less than the genus (=3)
            sage: exponents, t = c.lyapunov_exponents_H_plus(nb_vectors=1, zero_test=True, nb_experiments=1,
            ....:                                            teichmueller_time=1000, seed=1)
            sage: len(exponents), math.isnan(t.error)
            (1, True)

        The zero test of the characters: a character as ``zero_test`` needs
        ``isotypic_decomposition``, and the tested characters need an
        exponent after the first `k`::

            sage: chars = c._real_characters()[0]
            sage: c.lyapunov_exponents_H_plus(nb_vectors=1, zero_test=chars[0])
            Traceback (most recent call last):
            ...
            ValueError: zero_test with a character needs isotypic_decomposition
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition=True, zero_test=True)
            Traceback (most recent call last):
            ...
            ValueError: zero_test=True needs a character with a number of exponents below its dimension
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition={chars[0]: None}, zero_test=True)
            Traceback (most recent call last):
            ...
            ValueError: zero_test=True needs a character with a number of exponents below its dimension
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition={chars[4]: 3})
            Traceback (most recent call last):
            ...
            ValueError: the number of exponents of the character ... is 3: it must be an integer between 0 and its dimension 2
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition=[chars[0]], zero_test=chars[4])
            Traceback (most recent call last):
            ...
            ValueError: zero_test: the character ... is not selected
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition={chars[0]: None, chars[4]: 0},
            ....:                             zero_test=chars[0])
            Traceback (most recent call last):
            ...
            ValueError: zero_test: the number of exponents of the character ... must be below its dimension 1
            sage: c.lyapunov_exponents_H_plus(isotypic_decomposition={chars[0]: None, chars[4]: 2},
            ....:                             zero_test=[chars[4]])
            Traceback (most recent call last):
            ...
            ValueError: zero_test: the number of exponents of the character ... must be below its dimension 2

        A single experiment has no error with the characters::

            sage: exponents, tests = c.lyapunov_exponents_H_plus(
            ....:     isotypic_decomposition={chars[0]: None, chars[4]: 0}, zero_test=True,
            ....:     nb_experiments=1, teichmueller_time=1000, seed=2)
            sage: math.isnan(tests[1].error), tests[0]
            (True, None)
        """
        from surface_dynamics.interval_exchanges.lyapunov_exponents import _warn_nb_iterations_alone
        _warn_nb_iterations_alone(nb_iterations, teichmueller_time)
        return self._lyapunov_exponents_H_plus(
            nb_vectors=nb_vectors, nb_experiments=nb_experiments, nb_iterations=nb_iterations,
            output_file=output_file, return_speed=return_speed,
            isotypic_decomposition=isotypic_decomposition, return_char=return_char,
            verbose=verbose, floating_point=floating_point, seed=seed,
            return_error=return_error, teichmueller_time=teichmueller_time,
            orthogonalization_time=orthogonalization_time,
            orthogonalization=orthogonalization,
            return_covariance=return_covariance, zero_test=zero_test,
            isotypic_group=isotypic_group)

    def _lyapunov_exponents_H_plus(self, nb_vectors, nb_experiments, nb_iterations,
                                   output_file, return_speed, isotypic_decomposition,
                                   return_char, verbose, floating_point, seed,
                                   return_error, teichmueller_time,
                                   orthogonalization_time, orthogonalization,
                                   return_covariance, zero_test, isotypic_group='deck',
                                   unit_character=None):
        r"""
        Return the output of :meth:`lyapunov_exponents_H_plus`, whose
        arguments it takes, without the deprecation warning of
        ``nb_iterations`` alone: the public methods that call it have
        already given it.

        The default ``teichmueller_time`` and ``orthogonalization_time`` are
        resolved here, once the number of vectors of the run, the number of
        non-negative exponents and the characters are known.

        The first exponent of the block that holds the 1 of the output
        convention is left out of the test of the bias. With
        ``unit_character``, a selected character whose first exponent is
        that 1, for a caller that knows it, this is the block of that
        character. With ``None`` the method finds the block on an Abelian
        base: the first exponent without characters, the first exponent of
        the trivial character of the deck group, or of the mean part of the
        monodromy group.

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: c = iet.Permutation('a b c d', 'd c b a').cover([[0]] * 4, as_tuple=True)
            sage: r = c._lyapunov_exponents_H_plus(
            ....:     None, 2, 2**10, None, False, False, False, False, True, 1,
            ....:     False, None, None, 'auto', False, False)
            sage: len(r)
            2

        TESTS:

        The exponent 1 is not tested for its bias, which at these seeds the
        full run and its half would flag on it alone, without characters or
        with the trivial character of the deck group::

            sage: from surface_dynamics import Origami
            sage: o = Origami('(1,2)(3,4)(5,6)(7,8)(9,10)', '(2,3)(4,5)(6,7)(8,9)')
            sage: c = o._torus_cover()
            sage: len(c.lyapunov_exponents_H_plus(nb_experiments=10, teichmueller_time=500, seed=131))
            5
            sage: len(c.lyapunov_exponents_H_plus(nb_experiments=10, isotypic_decomposition=True,
            ....:                                 teichmueller_time=500, seed=131))
            2
        """
        import surface_dynamics.interval_exchanges.lyapunov_exponents as lyapunov_exponents
        import time
        from numbers import Integral
        from sage.matrix.constructor import matrix
        from sage.rings.real_double import RDF
        from surface_dynamics.misc.statistics import ratio_and_standard_error, ratio_gap_and_standard_error, ratio_covariance

        n = len(self)
        _check_isotypic_group(isotypic_group)
        monodromy = isotypic_group == 'monodromy'

        with_characters = isotypic_decomposition is not False and isotypic_decomposition is not None
        if with_characters:
            if nb_vectors is not None:
                raise ValueError("nb_vectors can not be given with isotypic_decomposition: "
                                 "give the number of exponents of each character as the values of a dict")
            if monodromy and not floating_point:
                raise ValueError("the parts of the monodromy group are computed in floating point: "
                                 "floating_point=False needs isotypic_group='deck'")
            chars, counts = self._selected_characters_and_counts(isotypic_decomposition, isotypic_group)

            def show(chi):
                # a part of the monodromy group by its index, a character
                # by itself
                return "part_%d" % chi if monodromy and not isinstance(chi, tuple) else chi

            if zero_test is True:
                zero_chars = None
            elif zero_test is False or zero_test is None:
                zero_chars = []
            else:
                if isinstance(zero_test, (set, frozenset)):
                    zero_test = list(zero_test)
                zero_chars = self._selected_characters(zero_test, isotypic_group)
                for chi in zero_chars:
                    if chi not in chars:
                        raise ValueError(f"zero_test: the character {show(chi)} is not selected")
            zero_test = zero_chars is None or bool(zero_chars)
        elif isinstance(zero_test, (tuple, list, set, frozenset)):
            raise ValueError("zero_test with a character needs isotypic_decomposition")

        genus = self.genus()
        if nb_vectors is None:
            nb_vectors = genus

        if output_file is None:
            from sys import stdout
            output_file = stdout
        elif isinstance(output_file, str):
            output_file = open(output_file, "w")

        nb_vectors = int(nb_vectors)
        nb_experiments = int(nb_experiments)
        if nb_iterations is not None:
            nb_iterations = int(nb_iterations)

        if nb_vectors < 0:
            raise ValueError("the number of vectors must be positive")
        if zero_test:
            if not with_characters:
                if nb_vectors >= genus:
                    raise ValueError("zero_test needs an exponent after the first nb_vectors (=%d): "
                                     "the number of vectors must be less than the genus (=%d)" % (nb_vectors, genus))
        elif nb_vectors == 0:
            output = [[]]
            if return_error:
                output.append([])
            if return_covariance:
                output.append(matrix(RDF, 0, 0))
            return tuple(output) if len(output) > 1 else output[0]
        if nb_experiments <= 0:
            raise ValueError("the number of experiments must be positive")
        if nb_iterations is not None and nb_iterations <= 0:
            raise ValueError("the number of iterations must be positive")

        if verbose:
            output_file.write("Stratum: {}\n".format(self.stratum()))

        gp, k, twin = self._lyapunov_raw_arguments()

        flatten = False
        if with_characters:
            if monodromy:
                projections, dimensions = self._monodromy_projectors(chars)
            else:
                projections, dimensions = self.isotypic_projectors(characters=chars,
                                                                   floating_point=floating_point)
            nc = len(dimensions)
            counts_given = list(counts)
            counts = list(counts)
            for i in range(nc):
                count = counts[i]
                if count is None:
                    counts[i] = dimensions[i]
                elif not isinstance(count, Integral) or not 0 <= count <= dimensions[i]:
                    raise ValueError("the number of exponents of the character %s is %s: "
                                     "it must be an integer between 0 and its dimension %d"
                                     % (show(chars[i]), count, dimensions[i]))
            tested = [False] * nc
            if zero_chars is None:
                tested = [counts_given[i] is not None and counts[i] < dimensions[i]
                          for i in range(nc)]
                if not any(tested):
                    raise ValueError("zero_test=True needs a character with a number of "
                                     "exponents below its dimension")
            else:
                for chi in zero_chars:
                    i = chars.index(chi)
                    if counts[i] >= dimensions[i]:
                        raise ValueError("zero_test: the number of exponents of the character %s "
                                         "must be below its dimension %d" % (show(chi), dimensions[i]))
                    tested[i] = True
            # a tested exponent follows the returned ones
            call_dimensions = [counts[i] + tested[i] for i in range(nc)]
            if not sum(call_dimensions):
                # no vector to follow: the speed is the only output used,
                # and one vector without projection computes it fastest
                projections = None
                call_dimensions = [1]
        else:
            projections = None
            dimensions = counts = [nb_vectors]
            tested = [bool(zero_test)]
            call_dimensions = [nb_vectors + 1] if zero_test else dimensions

        # the non-negative exponents: the genus, or the dimensions of the
        # selected characters
        nb_nonnegative = int(sum(dimensions) if with_characters else genus)
        nb_iterations, teichmueller_time, orthogonalization_time = lyapunov_exponents._resolve_counts(
            nb_iterations, teichmueller_time, orthogonalization_time,
            int(n), int(self.degree()), int(sum(call_dimensions)), nb_nonnegative,
            0 if projections is None else len(dimensions), nb_experiments)

        t0 = time.time()
        records, nb_failed, nb_capped = lyapunov_exponents._lyapunov_exponents_H_plus_cover_raw(
            gp, k, twin, self._permut_cover, nb_experiments, nb_iterations,
            call_dimensions, projections, seed=seed,
            teichmueller_time=teichmueller_time,
            orthogonalization_time=orthogonalization_time,
            orthogonalization=orthogonalization)
        lyapunov_exponents._report_failed_experiments(
            nb_failed, nb_experiments, nb_capped)
        t1 = time.time()
        nb_kept = len(records)

        # the exponents are ratios of sums over the experiments: the speed
        # is the Teichmueller time per step and an exponent the log of the
        # norm growth per Teichmueller time
        nn = sum(call_dimensions) + 1
        steps = [r[0] for r in records]
        times = [r[1][0] for r in records]
        times_half = [r[3][0] for r in records]
        lexp = sum(times) / sum(steps)
        res = [lexp]
        res_err = [float('nan')]
        res_gap = [float('nan')]
        res_gap_err = [float('nan')]
        all_nums = [None]
        all_nums_half = [None]
        for j in range(1, nn):
            if projections is None and nn == 2:
                # a single vector without projections: L1 norms
                num = [r[1][1] for r in records]
                num_half = [r[3][1] for r in records]
            else:
                # squared norms
                num = [r[1][j] / 2 for r in records]
                num_half = [r[3][j] / 2 for r in records]
            m, e = ratio_and_standard_error(num, times)
            g, ge = ratio_gap_and_standard_error(num, times, num_half, times_half)
            res.append(m)
            res_err.append(e)
            res_gap.append(g)
            res_gap_err.append(ge)
            all_nums.append(num)
            all_nums_half.append(num_half)

        # the vectors of a character are consecutive, the tested one after
        # the returned ones
        starts = []
        start = 1
        for i in range(len(counts)):
            starts.append(start)
            start += counts[i] + tested[i]
        labels = []
        nums = []
        gaps = []
        gap_errors = []
        zeros = [None] * len(counts)
        zero_labels = [None] * len(counts)
        if with_characters:
            # the name of each selected character in the labels: its index
            # among the characters of the group, or that of the part of the
            # monodromy group
            names = []
            char_index = None
            for chi in chars:
                if monodromy and not isinstance(chi, tuple):
                    names.append("part_%d" % chi)
                    continue
                if char_index is None:
                    char_index = {psi: i for i, psi in enumerate(self._real_characters(isotypic_group)[0])}
                names.append("char_%d" % char_index[chi])
            # the characters returned with return_char
            if monodromy and return_char:
                part_characters = self._monodromy_part_characters()
                out_chars = [chi if isinstance(chi, tuple) else part_characters[chi] for chi in chars]
            else:
                out_chars = chars
        # the block whose first exponent is the 1 of the output convention
        unit = None
        if unit_character is not None:
            unit = chars.index(unit_character)
        elif isinstance(self._base, PermutationIET):
            if not with_characters:
                unit = 0
            elif monodromy:
                if 0 in chars:
                    unit = chars.index(0)
            else:
                for i, chi in enumerate(chars):
                    if all(v.is_one() for v in chi):
                        unit = i
                        break
        for i in range(len(counts)):
            for j in range(starts[i], starts[i] + counts[i]):
                nums.append(all_nums[j])
                if i == unit and j == starts[i]:
                    # its value is known and its statistical error is small
                    # against the bias of order 1/T, so the comparison of
                    # the full and the half runs would flag it for nothing;
                    # its estimate still enters the covariance
                    continue
                if with_characters:
                    labels.append("theta_%d of %s" % (j - starts[i] + 1, names[i]))
                else:
                    labels.append("theta_%d" % j)
                gaps.append(res_gap[j])
                gap_errors.append(res_gap_err[j])
        lyapunov_exponents._report_bias(labels, gaps, gap_errors, nb_kept)
        for i in range(len(counts)):
            if tested[i]:
                j = starts[i] + counts[i]
                if with_characters:
                    label = "theta_%d of %s" % (counts[i] + 1, names[i])
                    advice = "raise the number of exponents of %s in isotypic_decomposition" % names[i]
                else:
                    label = "theta_%d" % j
                    advice = "raise nb_vectors"
                zero_labels[i] = label
                zeros[i] = lyapunov_exponents._zero_test(label, all_nums[j], times,
                                                         all_nums_half[j], times_half, advice=advice)

        res_final = []
        err_final = []

        if verbose:
            from math import log, floor
            output_file.write("sample of %d experiments\n" % nb_experiments)
            if nb_failed:
                output_file.write("%d failed experiments (non-finite value or tie of two lengths)\n" % nb_failed)
            if nb_capped:
                output_file.write("%d experiments reached nb_iterations before teichmueller_time\n" % nb_capped)
            if teichmueller_time is None:
                output_file.write("%d iterations (~2^%d)\n" % (
                        nb_iterations,
                        floor(log(nb_iterations) / log(2))))
            elif nb_iterations is None:
                output_file.write("Teichmueller time %f per experiment\n" % teichmueller_time)
            else:
                output_file.write("Teichmueller time %f per experiment, at most %d iterations\n" % (
                        teichmueller_time, nb_iterations))
            output_file.write("elapsed time %s\n" % time.strftime("%H:%M:%S", time.gmtime(t1-t0)))
            output_file.write("Teichmueller time per Zorich step: %f\n" % lexp)

        if with_characters:
            nc = len(dimensions)
            for i_char in range(nc):
                i_0 = starts[i_char]
                res_int = []
                err_int = []
                if verbose:
                    output_file.write("##### %s #####\n" % names[i_char])
                    if not monodromy or isinstance(out_chars[i_char], tuple):
                        # the character of a part of the monodromy group
                        # is known with return_char only
                        output_file.write("chi = {}\n".format(out_chars[i_char]))
                    output_file.write("dim = {}\n".format(dimensions[i_char]))
                for i in range(i_0, i_0 + counts[i_char]):
                    m, e = res[i], res_err[i]
                    res_int.append(m)
                    err_int.append(e)
                    if verbose:
                        label = "theta_%d of %s" % (i - i_0 + 1, names[i_char])
                        output_file.write("%s          : %f (std. err. = %f)\n" % (label, m, e))
                        output_file.write("%s gap (full - half): %f (std. err. = %f)\n" % (
                                label, res_gap[i], res_gap_err[i]))
                zero = zeros[i_char]
                if zero is not None and verbose:
                    output_file.write("%s zero test: alpha = %f (std. err. = %f), reference = %f\n" % (
                            zero_labels[i_char], zero.alpha, zero.error, zero.reference))
                if return_char:
                    res_final.append((res_int, out_chars[i_char]))
                    err_final.append((err_int, out_chars[i_char]))
                else:
                    res_final.append(res_int)
                    err_final.append(err_int)

        else:
            for i in range(1, nb_vectors+1):
                m, e = res[i], res_err[i]
                if verbose:
                    output_file.write("theta_%d          : %f (std. err. = %f)\n" % (i, m, e))
                    output_file.write("theta_%d gap (full - half): %f (std. err. = %f)\n" % (
                            i, res_gap[i], res_gap_err[i]))
                res_final.append(m)
                err_final.append(e)
            zero = zeros[0]
            if zero is not None and verbose:
                output_file.write("%s zero test: alpha = %f (std. err. = %f), reference = %f\n" % (
                        zero_labels[0], zero.alpha, zero.error, zero.reference))

        if flatten:
            res_final = res_final[0]
            err_final = err_final[0]
        output = []
        if return_speed:
            output.append(lexp)
        output.append(res_final)
        if return_error:
            output.append(err_final)
        if return_covariance:
            _, covariance = ratio_covariance(nums, times)
            nb_returned = len(nums)
            output.append(matrix(RDF, nb_returned, nb_returned, [c for row in covariance for c in row]))
        if zero_test:
            if with_characters:
                if return_char:
                    output.append([(z, chi) for z, chi in zip(zeros, out_chars)])
                else:
                    output.append(zeros)
            else:
                output.append(zeros[0])
        return tuple(output) if len(output) > 1 else output[0]

    def masur_polygon(self, lengths, heights):
        r"""
        Return the Masur polygon for the given ``lengths`` and ``heights``.

        EXAMPLES::

            sage: from surface_dynamics import iet

            sage: p = iet.Permutation('a b c', 'c b a').cover(['(1,2)','(1,3)','(1,4)'])
            sage: S = p.masur_polygon([1,4,2], [2,0,-1])  # optional: sage_flatsurf
            sage: stratum = S.stratum()                   # optional: sage_flatsurf # random
            sage: stratum                                 # optional: sage_flatsurf
            H_4(3^2)
            sage: stratum = p.stratum()                   # optional: sage_flatsurf # random
            sage: stratum                                 # optional: sage_flatsurf
            H_4(3^2)
        """
        base_ring, triangles, tops, bots, mids = self._base._masur_polygon_helper(lengths, heights)

        from flatsurf import MutableOrientedSimilaritySurface
        S = MutableOrientedSimilaritySurface(base_ring)
        n = len(self._base)
        nt = len(triangles)
        d = self._degree_cover
        for _ in range(d):
            for t in triangles:
                S.add_polygon(t)
        for i in range(n):
            p1, e1 = tops[i]
            p2, e2 = bots[self._base._twin[0][i]]
            perm = self._permut_cover[self._base._labels[0][i]]
            for j in range(d):
                jj = perm[j]
                S.glue((p1 + nt*j, e1), (p2 + nt*jj, e2))
        for i in range(0, len(mids), 2):
            p1, e1 = mids[i]
            p2, e2 = mids[i+1]
            for j in range(d):
                S.glue((p1 + nt*j, e1), (p2 + nt*j, e2))
        S.set_immutable()
        return S


class RegularCover(PermutationCover):
    r"""
    An interval exchange permutation together with a regular covering data.

    EXAMPLES::

        sage: from surface_dynamics import *
        sage: p = iet.Permutation('a b c', 'c b a')
        sage: G = Zmod(3)
        sage: p.regular_cover(G, [1, 0, 2])
        Regular cover of degree 3 with group Multiplicative Abelian group isomorphic to C3 of the permutation:
        a b c
        c b a
        sage: G = AbelianGroup([2,4])
        sage: p.regular_cover(G, [(1,0), (0,0), (0,1)])
        Regular cover of degree 8 with group Multiplicative Abelian group isomorphic to C2 x C4 of the permutation:
        a b c
        c b a

        sage: G = GL(2, 3)
        sage: g1, g2 = G.gens()
        sage: p.regular_cover(G, [g1, g2, g1 * g2])
        Regular cover of degree 48 with group General Linear Group of degree 2 over Finite Field of size 3 of the permutation:
        a b c
        c b a

    An example using a semi-direct product built with GAP::

        sage: C1 = libgap.CyclicGroup(2^5)
        sage: C2 = libgap.CyclicGroup(2)
        sage: gens1 = libgap.GeneratorsOfGroup(C1)
        sage: gens2 = libgap.GeneratorsOfGroup(C2)
        sage: alpha = libgap.GroupHomomorphismByImages(C1, C1, [gens1[0]], [gens1[0]^(-1)])
        sage: phi = libgap.GroupHomomorphismByImages(C2, libgap.AutomorphismGroup(C1), [gens2[0]], [alpha])
        sage: G = libgap.SemidirectProduct(C2, phi, C1)
        sage: x = libgap.Image(libgap.eval("Embedding")(G, 2), gens1[0])
        sage: y = libgap.Image(libgap.eval("Embedding")(G, 1), gens2[0])
        sage: p = iet.Permutation('a b', 'b a')
        sage: pp = p.regular_cover(G, [x, y])
        sage: pp
        Regular cover of degree 64 with group <pc group of size 64 with 6 generators> of the permutation:
        a b
        b a
        sage: pp.isotypic_projectors()[1] == [1, 0, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]
        True
        sage: pp.lyapunov_exponents_H_plus(isotypic_decomposition=True)  # not tested (too long)
        [[1.000],
         [],
         [],
         [],
         [0.5065137173173205, 0.5064242515256905],
         [0.25364063157823696, 0.25344903617958725],
         [0.7562155727190676, 0.7562259157608896],
         [0.1267784864027805, 0.12676433404844129],
         [0.3806034038221321, 0.38056305175722355],
         [0.6287868199859215, 0.6287551837770511],
         [0.8797056039630107, 0.8797049392731162],
         [0.06522712186764967, 0.06491210232533576],
         [0.1903390673409358, 0.19013594965668126],
         [0.3173095347090416, 0.3171889234380455],
         [0.44497853721724967, 0.444804933849061],
         [0.5662613367551405, 0.5662491535341443],
         [0.6906239438432811, 0.6905716259455005],
         [0.8165503109407333, 0.8164624067719244],
         [0.9385523471932377, 0.9383981565833286]]
    """
    def __init__(self, base, grp, elts, check=True):
        gap_elts = elts
        gap_grp = None
        if isinstance(grp, GapElement):
            if not grp.IsGroup() or not grp.IsFinite():
                raise ValueError("grp must be a finite multiplicative group")
            gap_grp = grp
            grp = GroupLibGAP(grp)
        elif grp in _AddGroups:
            # dummy conversion of additive groups to GAP multiplicative groups
            from sage.rings.finite_rings.integer_mod_ring import IntegerModRing_generic
            if isinstance(grp, IntegerModRing_generic):
                from sage.groups.abelian_gps.abelian_group import AbelianGroup
                n = grp.order()
                gap_grp = libgap.AbelianGroup([n])
                grp = AbelianGroup([n])
                g, = grp.gens()
                pows = elts
                elts = [g**int(i) for i in pows]
                g, = gap_grp.GeneratorsOfGroup()
                gap_elts = [g**int(i) for i in pows]
            else:
                raise NotImplementedError("additive group unsupported")
        elif grp in _MulGroups:
            # the gap conversion of multiplicative group is a bit broken
            from sage.groups.abelian_gps.abelian_group import AbelianGroup_class
            if isinstance(grp, AbelianGroup_class):
                gap_grp = libgap.AbelianGroup(grp.gens_orders())
                gens = gap_grp.GeneratorsOfGroup()
                elts = [grp(x) for x in elts]
                gap_elts = [prod(g**int(i) for g, i in zip(gens, x.exponents()))
                            for x in elts]
        else:
            raise RuntimeError("only multiplicative groups are supported")

        self._grp = grp
        self._elts = [grp(x) for x in elts]
        self._invs = [~x for x in self._elts]

        self._gap_grp = libgap(grp) if gap_grp is None else gap_grp
        self._gap_elts = list(map(to_gap, gap_elts))

        # monodromy as permutations
        # The cardinality of a special linear group may be a rational number,
        # as Sage divides the order of the general linear group by q - 1: the
        # degree is converted to an integer.
        from sage.rings.integer_ring import ZZ
        d = ZZ(self._grp.cardinality())

        plist = []
        Glist = self._gap_grp.AsList()
        for g in self._gap_elts:
            p = libgap.ListPerm(libgap.Permutation(g, Glist, libgap.OnRight), d)
            plist.append([i.sage() - 1 for i in p])
        PermutationCover.__init__(self, base, d, plist)

    def group(self):
        r"""
        Return the (multiplicative) deck group of this regular cover.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.Permutation('a b c', 'c b a')
            sage: G = Zmod(3)
            sage: pp = p.regular_cover(G, [1, 0, 2])
            sage: pp.group()
            Multiplicative Abelian group isomorphic to C3
        """
        return self._grp

    def __repr__(self) -> str:
        return 'Regular cover of degree {} with group {} of the permutation:\n{}'.format(self.degree(), self.group(), str(self._base))

    def monodromy(self):
        r"""
        Return the list of group elements that determine this regular cover.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.Permutation('a b c', 'c b a')
            sage: G = Zmod(3)
            sage: pp = p.regular_cover(G, [1, 0, 2])
            sage: pp.monodromy()
            [f, 1, f^2]
        """
        return self._elts

    def degree(self):
        r"""
        Return the degree of this regular cover, the cardinality of its deck
        group.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.Permutation('a b c', 'c b a')
            sage: G = Zmod(3)
            sage: pp = p.regular_cover(G, [1, 0, 2])
            sage: pp.degree()
            3
        """
        from sage.rings.integer_ring import ZZ
        return ZZ(self._grp.cardinality())

    def profile(self):
        r"""
        Return the singularity profile of this iet cover.

        TESTS::

            sage: from surface_dynamics import *
            sage: from surface_dynamics.interval_exchanges.cover import PermutationCover
            sage: p = iet.GeneralizedPermutation('a a b c d', 'b e d c f f e')
            sage: G = Zmod(2)
            sage: pp = p.regular_cover(G, [1, 1, 1, 1, 1, 1])
            sage: pp.profile()
            [4, 4, 3, 3, 2, 2, 1, 1]
            sage: PermutationCover.profile(pp)
            [4, 4, 3, 3, 2, 2, 1, 1]

            sage: pp = p.regular_cover(G, [0, 1, 1, 1, 0, 0])
            sage: pp.profile()
            [6, 4, 4, 2, 1, 1, 1, 1]
            sage: PermutationCover.profile(pp)
            [6, 4, 4, 2, 1, 1, 1, 1]

            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: G = GL(2, GF(3))
            sage: g1 = G([[2,0],[0,1]])
            sage: g2 = G([[2,1],[2,0]])
            sage: pp = p.regular_cover(G, [g1, g2, g1])
            sage: pp.profile() == PermutationCover.profile(pp)
            True
            sage: pp = p.regular_cover(G, [g1, g1*~g2, g2])
            sage: pp.profile() == PermutationCover.profile(pp)
            True
        """
        from sage.combinat.partition import Partition

        d = self.degree()
        alphabet = self._base.alphabet()
        rank = alphabet.rank

        p = []
        for orbit in self._base.interval_diagram(sign=True, glue_ends=True):
            flat_orbit = []
            for x in orbit:
                if isinstance(x[0], tuple):
                    flat_orbit.extend(x)
                else:
                    flat_orbit.append(x)

            g = self._grp.one()
            for label, s in flat_orbit:
                if s == 1:
                    g = g * self._elts[rank(label)]
                elif s == -1:
                    g = g * self._invs[rank(label)]
                else:
                    raise RuntimeError

            a = len(orbit)
            o = g.order()
            assert d % o == 0
            p.extend([o * a] * (d // o))

        return Partition(sorted(p, reverse=True))

    def is_orientable(self) -> bool:
        r"""
        Return whether this regular cover parametrizes translation surfaces.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: p = iet.GeneralizedPermutation('a a b c d', 'b e d c f f e')
            sage: G = Zmod(2)
            sage: p.regular_cover(G, [1, 1, 1, 1, 1, 1]).is_orientable()
            False
            sage: p.regular_cover(G, [0, 1, 1, 1, 0, 0]).is_orientable()
            False
            sage: p.regular_cover(G, [1, 0, 0, 0, 1, 1]).is_orientable()
            True

            sage: p = iet.GeneralizedPermutation('a a b', 'b c c')
            sage: G = GL(2, GF(3))
            sage: g1 = G([[2,0],[0,1]])
            sage: g2 = G([[2,1],[2,0]])
            sage: p.regular_cover(G, [g1, g2, g1]).is_orientable()
            True
        """
        if isinstance(self._base, PermutationIET):
            return True
        if self.degree() % 2:
            return False

        G = self._gap_grp
        C = libgap.CyclicGroup(2)
        g, = C.GeneratorsOfGroup()
        o = C.Identity()
        p = self._base
        images = [None] * len(p)
        for i in range(2):
            for j in range(len(p._labels[i])):
                lab = p._labels[i][j]
                if images[lab] is None:
                    if p._twin[i][j][0] == i:
                        images[lab] = g
                    else:
                        images[lab] = o
        return libgap.GroupHomomorphismByImages(G, C, self._gap_elts, images) != libgap_fail
