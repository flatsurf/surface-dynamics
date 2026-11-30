r"""
Labelled permutations

A labelled (generalized) permutation is better suited to study the dynamic of
a translation surface than a reduced one (see the module
:mod:`surface_dynamics.interval_exchanges.reduced`). The latter is more adapted to the
study of strata. This kind of permutation was introduced by Yoccoz [Yoc06]_
(see also [MarMouYoc05]_).

In fact, there is a geometric counterpart of labelled permutations. They
correspond to translation surface with marked outgoing separatrices (i.e. we fi
a label for each of them).

Remarks that Rauzy diagram of reduced objects are significantly smaller than
the one for labelled object (for the permutation a b d b e / e d c a c the
labelled Rauzy diagram contains 8760 permutations, and the reduced only 73).
But, as it is in geometrical way, the labelled Rauzy diagram is a covering of
the reduced Rauzy diagram.

AUTHORS:

- Vincent Delecroix (2009-09-29) : initial version

- Vincent Delecroix (2010-02-11) : correction and simplification of datatypes

TESTS::

    sage: from surface_dynamics.interval_exchanges.labelled import LabelledPermutationIET
    sage: LabelledPermutationIET([['a','b','c'],['c','b','a']])
    a b c
    c b a
    sage: LabelledPermutationIET([[1,2,3,4],[4,1,2,3]])
    1 2 3 4
    4 1 2 3
    sage: from surface_dynamics.interval_exchanges.labelled import LabelledPermutationLI
    sage: LabelledPermutationLI([[1,1],[2,2,3,3,4,4]])
    1 1
    2 2 3 3 4 4
    sage: LabelledPermutationLI([['a','a','b','b','c','c'],['d','d']])
    a a b b c c
    d d
    sage: from surface_dynamics.interval_exchanges.labelled import FlippedLabelledPermutationIET
    sage: FlippedLabelledPermutationIET([[1,2,3],[3,2,1]],flips=[1,2])
    -1 -2  3
     3 -2 -1
    sage: FlippedLabelledPermutationIET([['a','b','c'],['b','c','a']],flips='b')
     a -b  c
    -b  c  a
    sage: from surface_dynamics.interval_exchanges.labelled import FlippedLabelledPermutationLI
    sage: FlippedLabelledPermutationLI([[1,1],[2,2,3,3,4,4]], flips=[1,4])
    -1 -1
     2  2  3  3 -4 -4
    sage: FlippedLabelledPermutationLI([['a','a','b','b'],['c','c']],flips='ac')
    -a -a  b  b
    -c -c
    sage: from surface_dynamics.interval_exchanges.labelled import LabelledRauzyDiagram
    sage: p = LabelledPermutationIET([[1,2,3],[3,2,1]])
    sage: d1 = LabelledRauzyDiagram(p)
    sage: p = LabelledPermutationIET([['a','b'],['b','a']])
    sage: d = p.rauzy_diagram()
    sage: g1 = d.path(p, 'top', 'bottom')
    sage: g1.matrix()
    [1 1]
    [1 2]
    sage: g2 = d.path(p, 'bottom', 'top')
    sage: g2.matrix()
    [2 1]
    [1 1]
    sage: p = LabelledPermutationIET([['a','b','c','d'],['d','c','b','a']])
    sage: d = p.rauzy_diagram()
    sage: g = d.path(p, 't', 't', 'b', 't', 'b', 'b', 't', 'b')
    sage: g
    Path of length 8 in a Rauzy diagram
    sage: g.is_loop()
    True
    sage: g.is_full()
    True
    sage: s1 = g.orbit_substitution()
    sage: print(s1)
    a->adbd, b->adbdbd, c->adccd, d->adcd
    sage: s2 = g.interval_substitution()
    sage: print(s2)
    a->abcd, b->bab, c->cdc, d->dcbababcd
    sage: s1.incidence_matrix() == s2.incidence_matrix().transpose()
    True
"""
# ***************************************************************************
#       Copyright (C) 2008 Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ***************************************************************************
from copy import copy

from sage.structure.sage_object import SageObject

from surface_dynamics.misc.permutation import perm_check, perm_init
import surface_dynamics.interval_exchanges.lyapunov_exponents as lyapunov_exponents  # the cython bindings

from sage.combinat.words.alphabet import Alphabet
from sage.combinat.words.morphism import WordMorphism

from sage.matrix.constructor import identity_matrix
from sage.rings.integer import Integer

from .template import (OrientablePermutationIET, OrientablePermutationLI,
                       FlippedPermutationIET, FlippedPermutationLI,
                       RauzyDiagram, FlippedRauzyDiagram,
                       interval_conversion, side_conversion)


class LabelledPermutation(SageObject):
    r"""
    General template for labelled objects.

    .. WARNING::

       Internal class! Do not use directly!
    """
    def __getitem__(self, i):
        r"""
        TESTS::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation([0,1,2,3],[3,2,1,0])
            sage: p[0][0]
            0
            sage: p[1][2]
            1
            sage: p = iet.Permutation('a b c','c b a')
            sage: p[0]
            ['a', 'b', 'c']
            sage: p[1]
            ['c', 'b', 'a']

            sage: p = iet.Permutation('a b', 'b a', flips='a')
            sage: p[0]
            ['a', 'b']
            sage: p = iet.GeneralizedPermutation('c p p', 't t c', flips='ct')
            sage: p[1]
            ['t', 't', 'c']
        """
        return list(map(self._alphabet.unrank, self._labels[i]))

    def list(self, flips=False):
        r"""
        Returns a list of two lists corresponding to the intervals.

        INPUT:

        - ``flips`` - boolean (default: False) - if ``True`` returns instead of
          letters use pair of letter and flip.

        OUTPUT: two lists of labels (or labels with flips)

        EXAMPLES::

            sage: from surface_dynamics import *

        The list of an permutation from iet::

            sage: p1 = iet.Permutation('1 2 3', '3 1 2')
            sage: p1.list()
            [['1', '2', '3'], ['3', '1', '2']]
            sage: p1.alphabet("abc")
            sage: p1.list()
            [['a', 'b', 'c'], ['c', 'a', 'b']]

        Recovering the permutation from this list (and the alphabet)::

            sage: q1 = iet.Permutation(p1.list(),alphabet=p1.alphabet())
            sage: p1 == q1
            True

        The list of a quadratic permutation::

            sage: p2 = iet.GeneralizedPermutation('g o o', 'd d g')
            sage: p2.list()
            [['g', 'o', 'o'], ['d', 'd', 'g']]

        Recovering the permutation::

            sage: q2 = iet.GeneralizedPermutation(p2.list(),alphabet=p2.alphabet())
            sage: p2 == q2
            True

        Some non-orientable examples::

            sage: p = iet.GeneralizedPermutation('0 0 1 2 2 1', '3 3', flips='1')
            sage: p.list(flips=True)
            [[('0', 1), ('0', 1), ('1', -1), ('2', 1), ('2', 1), ('1', -1)], [('3', 1), ('3', 1)]]
            sage: p.list(flips=False)
            [['0', '0', '1', '2', '2', '1'], ['3', '3']]

            sage: iet.Permutation('a b c', 'c b a').list(flips=True)
            [[('a', 1), ('b', 1), ('c', 1)], [('c', 1), ('b', 1), ('a', 1)]]

        The list can be used to reconstruct the permutation::

            sage: p = iet.Permutation('a b c','c b a',flips='ab')
            sage: p == iet.Permutation(p.list(), flips=p.flips())
            True

        ::

            sage: p = iet.GeneralizedPermutation('a b b c','c d d a',flips='ad')
            sage: p == iet.GeneralizedPermutation(p.list(), flips=p.flips())
            True
        """
        if flips:
            if self._flips is None:
                flips = [[1] * len(self._labels[0]), [1] * len(self._labels[1])]
            else:
                flips = self._flips
            a0 = list(zip(map(self._alphabet.unrank, self._labels[0]), flips[0]))
            a1 = list(zip(map(self._alphabet.unrank, self._labels[1]), flips[1]))
        else:
            a0 = list(map(self._alphabet.unrank, self._labels[0]))
            a1 = list(map(self._alphabet.unrank, self._labels[1]))

        return [a0,a1]

    def relabel(self, p):
        r"""
        Relabel this permutation according to ``p``.

        EXAMPLES::

            sage: from surface_dynamics import iet
            sage: p = iet.Permutation('a b c \n c b a')
            sage: p.relabel([2, 1, 0])
            sage: p
            c b a
            a b c
        """
        if not perm_check(p):
            p = perm_init(p, n=self._alphabet.cardinality())
        for i in range(2):
            for j in range(len(self._labels[i])):
                self._labels[i][j] = p[self._labels[i][j]]

    def rauzy_move_matrix(self, winner=None, side='right'):
        r"""
        Returns the Rauzy move matrix.

        This matrix corresponds to the action of a Rauzy move on the vector of
        lengths. By convention (to get a positive matrix), the matrix is define
        as the inverse transformation on the length vector.

        OUTPUT:

        matrix -- a square matrix of positive integers

        EXAMPLES:

            sage: from surface_dynamics import *

        ::

            sage: p = iet.Permutation('a b','b a')
            sage: p.rauzy_move_matrix('t')
            [1 0]
            [1 1]
            sage: p.rauzy_move_matrix('b')
            [1 1]
            [0 1]

        ::

            sage: p = iet.Permutation('a b c d','b d a c')
            sage: q = p.left_right_inverse()
            sage: m0 = p.rauzy_move_matrix(winner='top',side='right')
            sage: n0 = q.rauzy_move_matrix(winner='top',side='left')
            sage: m0 == n0
            True
            sage: m1 = p.rauzy_move_matrix(winner='bottom',side='right')
            sage: n1 = q.rauzy_move_matrix(winner='bottom',side='left')
            sage: m1 == n1
            True
        """
        if winner is None and side is None:
            return identity_matrix(len(self))

        winner = interval_conversion(winner)
        side = side_conversion(side)

        winner_letter = self._labels[winner][side]
        loser_letter = self._labels[1-winner][side]

        m = copy(identity_matrix(len(self)))
        m[winner_letter, loser_letter] = 1

        return m

    def rauzy_move_winner(self,winner=None,side=None):
        r"""
        Returns the winner of a Rauzy move.

        INPUT:

        - ``winner`` - either 'top' or 'bottom' ('t' or 'b' for short)

        - ``side`` - either 'left' or 'right' ('l' or 'r' for short)

        OUTPUT:

        -- a label

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c d','b d a c')
            sage: p.rauzy_move_winner('top','right')
            'd'
            sage: p.rauzy_move_winner('bottom','right')
            'c'
            sage: p.rauzy_move_winner('top','left')
            'a'
            sage: p.rauzy_move_winner('bottom','left')
            'b'

        ::

            sage: p = iet.GeneralizedPermutation('a b b c','d c a e d e')
            sage: p.rauzy_move_winner('top','right')
            'c'
            sage: p.rauzy_move_winner('bottom','right')
            'e'
            sage: p.rauzy_move_winner('top','left')
            'a'
            sage: p.rauzy_move_winner('bottom','left')
            'd'
        """
        if winner is None and side is None:
            return None

        winner = interval_conversion(winner)
        side = side_conversion(side)

        return self[winner][side]

    def rauzy_move_loser(self,winner=None,side=None):
        r"""
        Returns the loser of a Rauzy move

        INPUT:

        - ``winner`` - either 'top' or 'bottom' ('t' or 'b' for short)

        - ``side`` - either 'left' or 'right' ('l' or 'r' for short)

        OUTPUT:

        -- a label

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c d','b d a c')
            sage: p.rauzy_move_loser('top','right')
            'c'
            sage: p.rauzy_move_loser('bottom','right')
            'd'
            sage: p.rauzy_move_loser('top','left')
            'b'
            sage: p.rauzy_move_loser('bottom','left')
            'a'
        """
        if winner is None and side is None:
            return None

        winner = interval_conversion(winner)
        side = side_conversion(side)

        return self[1-winner][side]

def LabelledPermutationsIET_iterator(
    nintervals=None,
    irreducible=True,
    alphabet=None):
    r"""
    Returns an iterator over labelled permutations.

    INPUT:

    - ``nintervals`` - integer or None

    - ``irreducible`` - boolean (default: True)

    - ``alphabet`` - something that should be converted to an alphabet of at least nintervals letters

    OUTPUT:

    iterator -- an iterator over permutations

    TESTS::

        sage: from surface_dynamics import iet

        sage: for p in sorted(iet.Permutations_iterator(2, alphabet="ab")):
        ....:     print("%s\n****" % p)  #indirect doctest
        a b
        b a
        ****
        b a
        a b
        ****
        sage: for p in iet.Permutations_iterator(3, alphabet="abc"):
        ....:     print("%s\n*****" %p)   #indirect doctest
        a b c
        b c a
        *****
        a b c
        c a b
        *****
        a b c
        c b a
        *****
        a c b
        b a c
        *****
        a c b
        b c a
        *****
        a c b
        c b a
        *****
        b a c
        a c b
        *****
        b a c
        c a b
        *****
        b a c
        c b a
        *****
        b c a
        a b c
        *****
        b c a
        a c b
        *****
        b c a
        c a b
        *****
        c a b
        a b c
        *****
        c a b
        b a c
        *****
        c a b
        b c a
        *****
        c b a
        a b c
        *****
        c b a
        a c b
        *****
        c b a
        b a c
        *****
    """
    from itertools import product
    from sage.combinat.permutation import Permutations

    if irreducible is False:
        if nintervals is None:
            raise ValueError("choose a number of intervals")
        else:
            assert(isinstance(nintervals,(int,Integer)))
            assert(nintervals > 0)

            def f(x):
                return LabelledPermutationIET([list(x[0]), list(x[1])],
                                              alphabet=alphabet, reduced=False)

            alphabet = Alphabet(alphabet)
            g = lambda x: [alphabet.unrank(k-1) for k in x]
            P = map(g, Permutations(nintervals))
            return map(f,product(P,repeat=2))

    return (x for x in LabelledPermutationsIET_iterator(nintervals,
                                                        False, alphabet)
            if x.is_irreducible())


class LabelledPermutationIET(LabelledPermutation, OrientablePermutationIET):
    """
    Labelled permutation for iet

    EXAMPLES::

        sage: from surface_dynamics import *

    Reducibility testing::

        sage: p = iet.Permutation('a b c', 'c b a')
        sage: p.is_irreducible()
        True

        sage: q = iet.Permutation('a b c d', 'b a d c')
        sage: q.is_irreducible()
        False

    Rauzy movability and Rauzy move::

        sage: p = iet.Permutation('a b c', 'c b a')
        sage: p.has_rauzy_move('top')
        True
        sage: p.rauzy_move('bottom')
        a c b
        c b a
        sage: p.has_rauzy_move('top')
        True
        sage: p.rauzy_move('top')
        a b c
        c a b

    Rauzy diagram::

        sage: p = iet.Permutation('a b c', 'c b a')
        sage: d = p.rauzy_diagram()
        sage: p in d
        True
    """
    def reduced(self):
        r"""
        Returns the associated reduced abelian permutation.

        OUTPUT:

        a reduced permutation -- the underlying reduced permutation


        EXAMPLES:

            sage: from surface_dynamics import *

            sage: p = iet.Permutation("a b c d","d c a b")
            sage: q = iet.Permutation("a b c d","d c a b",reduced=True)
            sage: p.reduced() == q
            True
        """
        from .reduced import ReducedPermutationIET

        return ReducedPermutationIET(self.list(), alphabet=self._alphabet, reduced=True)

    def rauzy_move_interval_substitution(self,winner=None,side=None):
        r"""
        Returns the interval substitution associated.

        INPUT:

        - ``winner`` - the winner interval ('top' or 'bottom')

        - ``side`` - (default: 'right') the side ('left' or 'right')

        OUTPUT:

        WordMorphism -- a substitution on the alphabet of the permutation

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b','b a')
            sage: print(p.rauzy_move_interval_substitution('top','right'))
            a->a, b->ba
            sage: print(p.rauzy_move_interval_substitution('bottom','right'))
            a->ab, b->b
            sage: print(p.rauzy_move_interval_substitution('top','left'))
            a->ba, b->b
            sage: print(p.rauzy_move_interval_substitution('bottom','left'))
            a->a, b->ab
        """
        d = dict([(letter,[letter]) for letter in self.letters()])

        if winner is None and side is None:
            return WordMorphism(d)

        winner = interval_conversion(winner)
        side = side_conversion(side)

        winner_letter = self.rauzy_move_winner(winner,side)
        loser_letter = self.rauzy_move_loser(winner,side)

        if side == 0:
            d[winner_letter] = [loser_letter,winner_letter]
        else:
            d[winner_letter] = [winner_letter,loser_letter]

        return WordMorphism(d)

    def rauzy_move_orbit_substitution(self,winner=None,side=None):
        r"""
        Return the action of the rauzy_move on the orbit.

        INPUT:

        - ``i`` - integer

        - ``winner`` - the winner interval ('top' or 'bottom')

        - ``side`` - (default: 'right') the side ('right' or 'left')

        OUTPUT:

        WordMorphism -- a substitution on the alphabet of self

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b','b a')
            sage: print(p.rauzy_move_orbit_substitution('top','right'))
            a->ab, b->b
            sage: print(p.rauzy_move_orbit_substitution('bottom','right'))
            a->a, b->ab
            sage: print(p.rauzy_move_orbit_substitution('top','left'))
            a->a, b->ba
            sage: print(p.rauzy_move_orbit_substitution('bottom','left'))
            a->ba, b->b

        TESTS::

            sage: p = iet.Permutation('a1 a2', 'a2 a1')
            sage: p.rauzy_move_orbit_substitution('top','right').codomain().alphabet()
            {'a1', 'a2'}
        """
        d = dict([(letter,[letter]) for letter in self.letters()])

        if winner is None and side is None:
            return WordMorphism(d)

        winner = interval_conversion(winner)
        side = side_conversion(side)

        loser_letter = self.rauzy_move_loser(winner,side)

        top_letter = self.alphabet().unrank(self._labels[0][side])
        bottom_letter = self.alphabet().unrank(self._labels[1][side])

        d[loser_letter] = [bottom_letter,top_letter]

        return WordMorphism(d)

    def rauzy_diagram(self, **args):
        """
        Returns the associated Rauzy diagram.

        For more information try help(iet.RauzyDiagram).

        OUTPUT:

        Rauzy diagram -- the Rauzy diagram of the permutation

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c', 'c b a')
            sage: d = p.rauzy_diagram()
        """
        return LabelledRauzyDiagram(self, **args)

    def lyapunov_exponents_approx(self, nb_vectors=None, nb_experiments=10,
                                  nb_iterations=None, return_speed=False,
                                  verbose=False, output_file=None, seed=None,
                                  return_error=False, teichmueller_time=None,
                                  orthogonalization_time=None,
                                  orthogonalization='auto',
                                  return_covariance=False, zero_test=False):
        r"""
        Return approximate Lyapunov exponents of the KZ-cocycle.

        INPUT:

        - ``nb_iterations`` -- a positive integer or ``None`` (default);
          with ``teichmueller_time``, the maximal number of Zorich steps
          (each a maximal run of Rauzy steps with the same winner) of each
          experiment. Alone it is deprecated: each experiment then runs
          ``nb_iterations`` Zorich steps, whose Teichmüller time depends on
          the stratum, and a ``DeprecationWarning`` is issued

        - ``seed`` -- an integer between 0 and `2^{64} - 1`, or ``None``
          (default) to draw one from the random state of Sage; the same seed
          gives the same output

        - ``return_error`` -- whether to return the pair ``(exponents,
          errors)``, where ``errors`` are the standard errors of the ratios
          of the sums over the experiments (default ``False``); they do not
          account for the bias of a finite orbit piece

        - ``teichmueller_time`` -- a positive real number or ``None``
          (default); the Teichmüller time of each experiment, which stops at
          the first Rauzy step at which it reaches it. The fluctuations of an
          experiment are of order `T^{-1/2}` and the Teichmüller time of a
          Rauzy step depends on the stratum, so that a given time gives a
          comparable precision on every stratum. ``nb_iterations`` is then a
          cap: an experiment that reaches it first is left out with a
          warning. With both counts ``None``, the default time: a
          deterministic function of the input sized for a call of a few
          seconds, the same on every machine, so that a seed gives the same
          output everywhere (see
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`).

        - ``orthogonalization_time`` -- a non-negative finite real number,
          or ``None`` (default) for the default interval; the vectors are
          orthogonalized only once the Teichmüller time has grown by this
          amount (0: at every step). The default is 16 up to the genus
          vectors, which carry the non-negative exponents only, and 4 beyond,
          where the negative exponents widen the gap between the exponents
          carried and lose their accuracy sooner; see
          ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``
          for its cost and accuracy.

        - ``orthogonalization`` -- (default: ``'auto'``) the method that
          orthonormalizes the vectors: ``'gram-schmidt'``, the classical
          Gram-Schmidt process, whose loss of orthogonality grows with twice
          the exponent of that of an LQ factorization; ``'householder'``, a
          Householder LQ factorization written in C; ``'lapack'``, that of
          LAPACK; or ``'auto'``, ``'householder'`` for at most 22 vectors and
          ``'lapack'`` above; see
          ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``.
          A single vector is never orthogonalized and ignores it.

        - ``return_covariance`` -- whether to return the covariance matrix of
          the exponents, last among the outputs (default ``False``). See
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`.

        - ``zero_test`` -- whether to test that the exponent after the first
          ``nb_vectors`` is zero, the test being returned last (default
          ``False``). See :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`.

        The other arguments are those of
        :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`.

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation([1,2,3],[3,2,1])
            sage: p.lyapunov_exponents_approx()  # long time  # abs tol .1
            [1.000]
            sage: a = p.lyapunov_exponents_approx(nb_experiments=2, teichmueller_time=700, seed=5)
            sage: b = p.lyapunov_exponents_approx(nb_experiments=2, teichmueller_time=700, seed=5)
            sage: a == b
            True

            sage: p = iet.Permutation('a b c d', 'd c b a')
            sage: exponents, errors = p.lyapunov_exponents_approx(nb_experiments=4,
            ....:                         teichmueller_time=490, seed=1, return_error=True)
            sage: exponents, errors  # random
            ([1.033, 0.324], [0.018, 0.055])
            sage: len(exponents) == len(errors) == 2
            True

        Each experiment stopped at a Teichmüller time::

            sage: speed, exponents = p.lyapunov_exponents_approx(nb_experiments=2, nb_iterations=2**14,
            ....:                                                teichmueller_time=100, return_speed=True, seed=1)
            sage: len(exponents)
            2
            sage: speed, exponents  # random
            (0.47, [1.002, 0.33])

        The covariance gives the error of the sum of the exponents (here with
        ``nb_iterations`` alone, a number of Zorich steps, which is
        deprecated)::

            sage: exponents, C = p.lyapunov_exponents_approx(nb_experiments=4,
            ....:                         nb_iterations=2**10, seed=1, return_covariance=True)
            doctest:warning
            ...
            DeprecationWarning: nb_iterations without teichmueller_time is deprecated: nb_iterations counts Zorich steps, whose Teichmüller time depends on the stratum; give teichmueller_time, of which nb_iterations is then a cap on the Zorich steps
            sage: v = vector(RDF, [1, 1])
            sage: sqrt(v * C * v)  # random
            0.0575

        The second exponent of `H(2)` is positive, and the zero test sees it::

            sage: p = Stratum([2], k=1).unique_component().permutation_representative(reduced=False)
            sage: p.lyapunov_exponents_approx(nb_vectors=1, zero_test=True, nb_experiments=10,
            ....:                             teichmueller_time=200, seed=1)  # random
            doctest:warning
            ...
            RuntimeWarning: the exponent theta_2 does not look like zero: between the half run and the full run the logarithm of its norm grows like T^alpha with alpha = 0.98 (standard error 0.07), against 0.20 for a zero exponent; it may be positive: raise nb_vectors
            ([0.99...], ZeroTest(alpha=0.97..., error=0.069..., reference=0.20...))

        With all four vectors of `H(2)`, the worst case, orthogonalizing at
        the default interval (4 here, beyond the genus) instead of at every
        step changes the exponents far below their error::

            sage: a = p.lyapunov_exponents_approx(nb_experiments=4, teichmueller_time=3900, nb_vectors=4, seed=1, orthogonalization_time=0)
            sage: b = p.lyapunov_exponents_approx(nb_experiments=4, teichmueller_time=3900, nb_vectors=4, seed=1)
            sage: max(abs(x - y) for x, y in zip(a, b)) < 1e-8
            True

        The Gram-Schmidt process and the LQ factorization of LAPACK agree on
        the same orbit::

            sage: a = p.lyapunov_exponents_approx(nb_experiments=4, teichmueller_time=2000, nb_vectors=4, seed=1, orthogonalization='gram-schmidt')
            sage: b = p.lyapunov_exponents_approx(nb_experiments=4, teichmueller_time=2000, nb_vectors=4, seed=1, orthogonalization='lapack')
            sage: max(abs(x - y) for x, y in zip(a, b)) < 1e-8
            True

        TESTS::

            sage: p.lyapunov_exponents_approx(nb_experiments=2, nb_iterations=2**10, nb_vectors=2, seed=1, orthogonalization_time=-1)
            Traceback (most recent call last):
            ...
            ValueError: orthogonalization_time (=-1) must be a non-negative finite real number
            sage: p.lyapunov_exponents_approx(nb_experiments=2, nb_iterations=2**10, nb_vectors=2, seed=1, orthogonalization='qr')
            Traceback (most recent call last):
            ...
            ValueError: orthogonalization (='qr') must be 'auto', 'gram-schmidt', 'householder' or 'lapack'
        """
        from surface_dynamics.interval_exchanges.lyapunov_exponents import _warn_nb_iterations_alone
        _warn_nb_iterations_alone(nb_iterations, teichmueller_time)
        if self._flips:
            raise NotImplementedError("Lyapunov exponents not implemented for permutations with flips")
        c = self.cover([[0]]*len(self), as_tuple=True)
        return c._lyapunov_exponents_H_plus(
                    nb_vectors=nb_vectors, nb_experiments=nb_experiments,
                    nb_iterations=nb_iterations, output_file=output_file,
                    return_speed=return_speed, isotypic_decomposition=False,
                    return_char=False, verbose=verbose, floating_point=True, seed=seed,
                    return_error=return_error, teichmueller_time=teichmueller_time,
                    orthogonalization_time=orthogonalization_time,
                    orthogonalization=orthogonalization,
                    return_covariance=return_covariance, zero_test=zero_test)

class LabelledPermutationLI(LabelledPermutation, OrientablePermutationLI):
    r"""
    Labelled quadratic (or generalized) permutation

    EXAMPLES::

        sage: from surface_dynamics import *

    Reducibility testing::

        sage: p = iet.GeneralizedPermutation('a b b', 'c c a')
        sage: p.is_irreducible()
        True

    Reducibility testing with associated decomposition::

        sage: p = iet.GeneralizedPermutation('a b c a', 'b d d c')
        sage: p.is_irreducible()
        False
        sage: test, decomposition = p.is_irreducible(return_decomposition = True)
        sage: test
        False
        sage: decomposition
        (['a'], ['c', 'a'], [], ['c'])

    Rauzy movability and Rauzy move::

        sage: p = iet.GeneralizedPermutation('a a b b c c', 'd d')
        sage: p.has_rauzy_move(0)
        False
        sage: p.has_rauzy_move(1)
        True
        sage: q = p.rauzy_move(1)
        sage: q
        a a b b c
        c d d
        sage: q.has_rauzy_move(0)
        True
        sage: q.has_rauzy_move(1)
        True

    Rauzy diagrams::

        sage: p = iet.GeneralizedPermutation('0 0 1 1','2 2')
        sage: r = p.rauzy_diagram()
        sage: p in r
        True
    """
    def has_right_rauzy_move(self, winner) -> bool:
        r"""
        Test of Rauzy movability with a specified winner)

        A quadratic (or generalized) permutation is rauzy_movable type
        depending on the possible length of the last interval. It's
        dependent of the length equation.

        INPUT:

        - ``winner`` - 'top' (or 't' or 0) or 'bottom' (or 'b' or 1)

        OUTPUT:

        bool -- True if self has a Rauzy move

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a a','b b')
            sage: p.has_right_rauzy_move('top')
            False
            sage: p.has_right_rauzy_move('bottom')
            False

        ::

            sage: p = iet.GeneralizedPermutation('a a b','b c c')
            sage: p.has_right_rauzy_move('top')
            True
            sage: p.has_right_rauzy_move('bottom')
            True

        ::

            sage: p = iet.GeneralizedPermutation('a a','b b c c')
            sage: p.has_right_rauzy_move('top')
            True
            sage: p.has_right_rauzy_move('bottom')
            False

        ::

            sage: p = iet.GeneralizedPermutation('a a b b','c c')
            sage: p.has_right_rauzy_move('top')
            False
            sage: p.has_right_rauzy_move('bottom')
            True
        """
        winner = interval_conversion(winner)
        loser = self._labels[1 - winner][-1]

        # the same letter at the right-end (False)
        if self._labels[0][-1] == self._labels[1][-1]:
            return False

        # the winner (or loser) letter is repeated on the other interval (True)
        if self._labels[0][-1] in self._labels[1]: return True
        if self._labels[1][-1] in self._labels[0]: return True

        # the loser letters is the only letter repeated in the loser
        # interval (False)
        for i, c in enumerate(self._labels[1-winner]):
            if c != loser and c in self._labels[1-winner][i+1:]:
                return True

        return False

    def right_rauzy_move(self, winner):
        r"""
        Perform a Rauzy move on the right (the standard one).

        INPUT:

        - ``winner`` - 'top' (or 't' or 0) or 'bottom' (or 'b' or 1)

        OUTPUT:

        boolean -- True if self has a Rauzy move

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a a b','b c c')
            sage: p.right_rauzy_move(0)
            a a b
            b c c
            sage: p.right_rauzy_move(1)
            a a
            b b c c

        ::

            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: p.right_rauzy_move(0)
            a a b b
            c c
            sage: p.right_rauzy_move(1)
            a b b
            c c a

        TESTS::

            sage: p = iet.GeneralizedPermutation('a a b','b c c')
            sage: q = p.top_bottom_inverse()
            sage: q = q.right_rauzy_move(0)
            sage: q = q.top_bottom_inverse()
            sage: q == p.right_rauzy_move(1)
            True
            sage: q = p.top_bottom_inverse()
            sage: q = q.right_rauzy_move(1)
            sage: q = q.top_bottom_inverse()
            sage: q == p.right_rauzy_move(0)
            True
            sage: p = p.left_right_inverse()
            sage: q = q.left_rauzy_move(0)
            sage: q = q.left_right_inverse()
            sage: q == p.right_rauzy_move(0)
            True
            sage: q = p.left_right_inverse()
            sage: q = q.left_rauzy_move(1)
            sage: q = q.left_right_inverse()
            sage: q == p.right_rauzy_move(1)
            True
        """
        result = copy(self)

        winner_letter = result._labels[winner][-1]
        loser_letter = result._labels[1-winner].pop(-1)

        if winner_letter in result._labels[winner][:-1]:
            loser_to = result._labels[winner].index(winner_letter)
            result._labels[winner].insert(loser_to, loser_letter)
        else:
            loser_to = result._labels[1-winner].index(winner_letter) + 1
            result._labels[1-winner].insert(loser_to, loser_letter)

        return result

    def left_rauzy_move(self, winner):
        r"""
        Perform a Rauzy move on the left.

        INPUT:

        - ``winner`` - 'top' or 'bottom'

        OUTPUT:

        permutation -- the Rauzy move of self

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a a b','b c c')
            sage: p.left_rauzy_move(0)
            a a b b
            c c
            sage: p.left_rauzy_move(1)
            a a b
            b c c

        ::

            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: p.left_rauzy_move(0)
            a b b
            c c a
            sage: p.left_rauzy_move(1)
            b b
            c c a a


        TESTS::

            sage: p = iet.GeneralizedPermutation('a a b','b c c')
            sage: q = p.top_bottom_inverse()
            sage: q = q.left_rauzy_move(0)
            sage: q = q.top_bottom_inverse()
            sage: q == p.left_rauzy_move(1)
            True
            sage: q = p.top_bottom_inverse()
            sage: q = q.left_rauzy_move(1)
            sage: q = q.top_bottom_inverse()
            sage: q == p.left_rauzy_move(0)
            True
            sage: q = p.left_right_inverse()
            sage: q = q.right_rauzy_move(0)
            sage: q = q.left_right_inverse()
            sage: q == p.left_rauzy_move(0)
            True
            sage: q = p.left_right_inverse()
            sage: q = q.right_rauzy_move(1)
            sage: q = q.left_right_inverse()
            sage: q == p.left_rauzy_move(1)
            True
        """
        result = copy(self)

        winner_letter = result._labels[winner][0]
        loser_letter = result._labels[1-winner].pop(0)

        if winner_letter in result._labels[winner][1:]:
            loser_to = result._labels[winner][1:].index(winner_letter)+2
            result._labels[winner].insert(loser_to, loser_letter)

        else:
            loser_to = result._labels[1-winner].index(winner_letter)
            result._labels[1-winner].insert(loser_to, loser_letter)

        return result

    def reduced(self):
        r"""
        Returns the associated reduced quadratic permutations.

        OUTPUT:

        permutation -- the underlying reduced permutation

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a a','b b c c')
            sage: q = p.reduced()
            sage: q
            a a
            b b c c
            sage: p.rauzy_move(0).reduced() == q.rauzy_move(0)
            True
        """
        from .reduced import ReducedPermutationLI

        return ReducedPermutationLI(self.list(),alphabet=self._alphabet, reduced=True)

    def rauzy_diagram(self, **kargs):
        r"""
        Returns the associated RauzyDiagram.

        OUTPUT:

        Rauzy diagram -- the Rauzy diagram of the permutation

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a b c b', 'c d d a')
            sage: d = p.rauzy_diagram()
            sage: p in d
            True

        For more information, try help(iet.RauzyDiagram)
        """
        return LabelledRauzyDiagram(self, **kargs)

    def lyapunov_exponents_H_plus(self, nb_vectors=None, nb_experiments=10,
                                  nb_iterations=None, return_speed=False,
                                  verbose=False, output_file=None, seed=None,
                                  return_error=False, teichmueller_time=None,
                                  orthogonalization_time=None,
                                  orthogonalization='auto',
                                  return_covariance=False, zero_test=False):
        r"""
        Compute the H^+ Lyapunov exponents of the stratum associated to this
        permutation.

        This method calls a C library. It might be  significantly faster if
        ``nb_vectors=1`` (or if it is not provided but genus is 1).

        INPUT:

        - ``nb_vectors`` -- the number of exponents to compute. The number of
          vectors must not exceed the dimension of the space!

         - ``nb_experiments`` -- the number of experiments to perform (default
           10). The error needs at least two experiments, and the warning on
           the bias about ten.

         - ``nb_iterations`` -- a positive integer or ``None`` (default);
           with ``teichmueller_time``, the maximal number of Zorich steps
           (each a maximal run of Rauzy steps with the same winner) of each
           experiment. Alone it is deprecated: each experiment then runs
           ``nb_iterations`` Zorich steps, whose Teichmüller time depends on
           the stratum, and a ``DeprecationWarning`` is issued.

        - ``verbose`` -- if ``True`` provide additional information rather than
          returning only the Lyapunov exponents (i.e. elapsed time, confidence
          intervals, ...)

        - ``output_file`` -- if provided (as a file object or a string) output
          the additional information in the given file rather than on the
          standard output.

        - ``seed`` -- an integer between 0 and `2^{64} - 1`, or ``None``
          (default) to draw one from the random state of Sage; the same seed
          gives the same output

        - ``return_error`` -- whether to return the pair ``(exponents,
          errors)``, where ``errors`` are the standard errors of the ratios
          of the sums over the experiments (default ``False``); they do not
          account for the bias of a finite orbit piece. See
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`.

        - ``teichmueller_time`` -- a positive real number or ``None``
          (default); the Teichmüller time of each experiment, which stops at
          the first Rauzy step at which it reaches it. The fluctuations of an
          experiment are of order `T^{-1/2}` and the Teichmüller time of a
          Rauzy step depends on the stratum, so that a given time gives a
          comparable precision on every stratum. ``nb_iterations`` is then a
          cap: an experiment that reaches it first is left out with a
          warning. With both counts ``None``, the default time: a
          deterministic function of the input sized for a call of a few
          seconds, the same on every machine, so that a seed gives the same
          output everywhere (see
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`).

        - ``orthogonalization_time`` -- a non-negative finite real number,
          or ``None`` (default) for the default interval; the vectors are
          orthogonalized only once the Teichmüller time has grown by this
          amount (0: at every step). The default is 16 up to the genus
          vectors, which carry the non-negative exponents only, and 4 beyond,
          where the negative exponents widen the gap between the exponents
          carried and lose their accuracy sooner; see
          ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``
          for its cost and accuracy.

        - ``orthogonalization`` -- (default: ``'auto'``) the method that
          orthonormalizes the vectors: ``'gram-schmidt'``, the classical
          Gram-Schmidt process, whose loss of orthogonality grows with twice
          the exponent of that of an LQ factorization; ``'householder'``, a
          Householder LQ factorization written in C; ``'lapack'``, that of
          LAPACK; or ``'auto'``, ``'householder'`` for at most 22 vectors and
          ``'lapack'`` above; see
          ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``.
          A single vector is never orthogonalized and ignores it.

        - ``return_covariance`` -- whether to return the covariance matrix of
          the exponents, last among the outputs (default ``False``). See
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`. The experiments
          of this method are independent of those of
          :meth:`lyapunov_exponents_H_minus`, so there is no covariance
          between the two spectra.

        - ``zero_test`` -- whether to test that the exponent after the first
          ``nb_vectors`` is zero, the test being returned last (default
          ``False``). See :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`.

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: Q = Stratum([1,1,-1,-1], k=2).unique_component()
            sage: p = Q.permutation_representative(reduced=False)
            sage: p.lyapunov_exponents_H_plus()  # long time  # abs tol .1
            [0.6666]
            sage: a = p.lyapunov_exponents_H_plus(nb_experiments=2, teichmueller_time=380, seed=5)
            sage: b = p.lyapunov_exponents_H_plus(nb_experiments=2, teichmueller_time=380, seed=5)
            sage: a == b
            True

        With ``nb_iterations`` alone, a number of Zorich steps, which is
        deprecated::

            sage: exponents, errors = p.lyapunov_exponents_H_plus(nb_experiments=4,
            ....:                         nb_iterations=2**10, seed=1, return_error=True)
            doctest:warning
            ...
            DeprecationWarning: nb_iterations without teichmueller_time is deprecated: nb_iterations counts Zorich steps, whose Teichmüller time depends on the stratum; give teichmueller_time, of which nb_iterations is then a cap on the Zorich steps
            sage: exponents, errors  # random
            ([0.692], [0.025])
            sage: len(exponents) == len(errors) == 1
            True

        Each experiment stopped at a Teichmüller time::

            sage: lexp = p.lyapunov_exponents_H_plus(nb_experiments=2, nb_iterations=2**14,
            ....:                                    teichmueller_time=100, seed=1)
            sage: len(lexp)
            1
            sage: lexp  # random
            [0.66]

            sage: Q_reg = Stratum([12], k=2).regular_component()
            sage: p_reg = Q_reg.permutation_representative(reduced=False)
            sage: lexp = p_reg.lyapunov_exponents_H_plus(teichmueller_time=28000)
            sage: lexp  # random
            [0.662, 0.448, 0.230, 0.087]
            sage: len(lexp)
            4
            sage: sum(lexp)  # abs tol .1
            1.428

            sage: Q_irr = Stratum([12], k=2).irregular_component()
            sage: p_irr = Q_irr.permutation_representative(reduced=False)
            sage: lexp = p_irr.lyapunov_exponents_H_plus(teichmueller_time=28000)
            sage: lexp  # random
            [0.747, 0.491, 0.245, 0.090]
            sage: len(lexp)
            4
            sage: sum(lexp)  # abs tol .1
            1.572
        """
        from surface_dynamics.interval_exchanges.lyapunov_exponents import _warn_nb_iterations_alone
        _warn_nb_iterations_alone(nb_iterations, teichmueller_time)
        if self._flips:
            raise NotImplementedError("Lyapunov exponents not implemented for permutations with flips")
        c = self.cover([[0]]*len(self), as_tuple=True)
        return c._lyapunov_exponents_H_plus(
                    nb_vectors=nb_vectors, nb_experiments=nb_experiments,
                    nb_iterations=nb_iterations, output_file=output_file,
                    return_speed=return_speed, isotypic_decomposition=False,
                    return_char=False, verbose=verbose, floating_point=True, seed=seed,
                    return_error=return_error, teichmueller_time=teichmueller_time,
                    orthogonalization_time=orthogonalization_time,
                    orthogonalization=orthogonalization,
                    return_covariance=return_covariance, zero_test=zero_test)

    def lyapunov_exponents_H_minus(self, nb_vectors=None, nb_experiments=10,
                                  nb_iterations=None, return_speed=False,
                                  verbose=False, output_file=None, seed=None,
                                  return_error=False, teichmueller_time=None,
                                  orthogonalization_time=None,
                                  orthogonalization='auto',
                                  return_covariance=False, zero_test=False):
        r"""
        Compute the H^- Lyapunov exponents of the stratum associated to this
        permutation.

        This method calls a C library.

        INPUT:

        - ``nb_vectors`` -- must be left to ``None``: the whole H^- spectrum
          is computed, its size being the dimension of the H^- isotypic
          component of the orientation cover

         - ``nb_experiments`` -- the number of experiments to perform (default
           10). The error needs at least two experiments, and the warning on
           the bias about ten.

         - ``nb_iterations`` -- a positive integer or ``None`` (default);
           with ``teichmueller_time``, the maximal number of Zorich steps
           (each a maximal run of Rauzy steps with the same winner) of each
           experiment. Alone it is deprecated: each experiment then runs
           ``nb_iterations`` Zorich steps, whose Teichmüller time depends on
           the stratum, and a ``DeprecationWarning`` is issued.

        - ``return_speed`` -- if ``True`` return the pair ``(speed, exponents)``
          where ``speed`` is the Teichmüller time per Zorich step, instead of
          the list of exponents alone. It converges as the run grows, the
          invariant measure of the Zorich induction being finite (the
          Teichmüller time per Rauzy step would tend to 0, the invariant
          measure of the Rauzy induction being infinite).

        - ``verbose`` -- if ``True`` provide additional information rather than
          returning only the Lyapunov exponents (i.e. elapsed time, confidence
          intervals, ...)

        - ``output_file`` -- if provided (as a file object or a string) output
          the additional information in the given file rather than on the
          standard output.

        - ``seed`` -- an integer between 0 and `2^{64} - 1`, or ``None``
          (default) to draw one from the random state of Sage; the same seed
          gives the same output

        - ``return_error`` -- whether to return the errors too (default
          ``False``): the output is then ``(exponents, errors)``, or ``(speed,
          exponents, errors)`` with ``return_speed``. The errors
          are the standard errors of the ratios of the sums over the
          experiments and do not account for the bias of a finite orbit
          piece: a ``RuntimeWarning`` names the exponents whose estimates
          from the full run and from its half differ beyond their
          statistical error; the exponent equal to 1 by the normalization
          is not tested. See
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`.

        - ``teichmueller_time`` -- a positive real number or ``None``
          (default); the Teichmüller time of each experiment, which stops at
          the first Rauzy step at which it reaches it. The fluctuations of an
          experiment are of order `T^{-1/2}` and the Teichmüller time of a
          Rauzy step depends on the stratum, so that a given time gives a
          comparable precision on every stratum. ``nb_iterations`` is then a
          cap: an experiment that reaches it first is left out with a
          warning. With both counts ``None``, the default time: a
          deterministic function of the input sized for a call of a few
          seconds, the same on every machine, so that a seed gives the same
          output everywhere (see
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`).

        - ``orthogonalization_time`` -- a non-negative finite real number,
          or ``None`` (default) for the default interval, 16: the vectors
          carry the non-negative exponents of the character only; the vectors
          are orthogonalized (and projected) only once the Teichmüller time
          has grown by this amount (0: at every step); see
          ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``
          for its cost and accuracy.

        - ``orthogonalization`` -- (default: ``'auto'``) the method that
          orthonormalizes the vectors: ``'gram-schmidt'``, the classical
          Gram-Schmidt process, whose loss of orthogonality grows with twice
          the exponent of that of an LQ factorization; ``'householder'``, a
          Householder LQ factorization written in C; ``'lapack'``, that of
          LAPACK; or ``'auto'``, ``'householder'`` for at most 22 vectors and
          ``'lapack'`` above; see
          ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``.

        - ``return_covariance`` -- whether to return the covariance matrix of
          the exponents, last among the outputs (default ``False``). See
          :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`. The experiments
          of this method are independent of those of
          :meth:`lyapunov_exponents_H_plus`, so there is no covariance between
          the two spectra.

        - ``zero_test`` -- must be left to ``False``: the exponents are
          computed through a character, with no number of positive exponents
          given

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: Q = Stratum([1,1,-1,-1], k=2).unique_component()
            sage: p = Q.permutation_representative(reduced=False)
            sage: lexp = p.lyapunov_exponents_H_minus()  # long time
            sage: lexp  # long time  # random
            [1.000, 0.333]
            sage: len(lexp)  # long time
            2
            sage: sum(lexp)  # long time  # abs tol .1
            1.333

            sage: res = p.lyapunov_exponents_H_minus(return_speed=True, teichmueller_time=24000)
            sage: res  # random
            (0.334, [1.000, 0.333])
            sage: speed, lexp = res
            sage: type(speed), type(lexp), len(lexp)
            (<class 'float'>, <class 'list'>, 2)

        With ``nb_iterations`` alone, a number of Zorich steps, which is
        deprecated::

            sage: exponents, errors = p.lyapunov_exponents_H_minus(nb_experiments=4,
            ....:                         nb_iterations=2**10, seed=1, return_error=True)
            doctest:warning
            ...
            DeprecationWarning: nb_iterations without teichmueller_time is deprecated: nb_iterations counts Zorich steps, whose Teichmüller time depends on the stratum; give teichmueller_time, of which nb_iterations is then a cap on the Zorich steps
            sage: exponents, errors  # random
            ([1.086, 0.351], [0.042, 0.031])
            sage: len(exponents) == len(errors) == 2
            True
            sage: res = p.lyapunov_exponents_H_minus(nb_experiments=4, teichmueller_time=380,
            ....:                                    seed=1, return_speed=True, return_error=True)
            sage: speed, exponents, errors = res
            sage: len(exponents) == len(errors) == 2
            True
            sage: res = p.lyapunov_exponents_H_minus(nb_experiments=4, teichmueller_time=380,
            ....:                                    seed=1, return_speed=True, return_error=True,
            ....:                                    return_covariance=True)
            sage: speed, exponents, errors, C = res
            sage: C.dimensions()
            (2, 2)

        Each experiment stopped at a Teichmüller time::

            sage: lexp = p.lyapunov_exponents_H_minus(nb_experiments=2, nb_iterations=2**14,
            ....:                                     teichmueller_time=100)
            sage: len(lexp)
            2
            sage: lexp  # random
            [1.00, 0.33]

            sage: Q_reg = Stratum([12], k=2).regular_component()
            sage: p_reg = Q_reg.permutation_representative(reduced=False)
            sage: lexp = p_reg.lyapunov_exponents_H_minus(teichmueller_time=14000)
            sage: lexp  # random
            [1.000, 0.309, 0.119]
            sage: len(lexp)
            3
            sage: sum(lexp)  # abs tol .1
            1.428

            sage: Q_irr = Stratum([12], k=2).irregular_component()
            sage: p_irr = Q_irr.permutation_representative(reduced=False)
            sage: lexp = p_irr.lyapunov_exponents_H_minus(teichmueller_time=14000)
            sage: lexp  # random
            [1.000, 0.444, 0.128]
            sage: len(lexp)
            3
            sage: sum(lexp)  # abs tol .1
            1.5725

        TESTS::

            sage: a = p.lyapunov_exponents_H_minus(nb_experiments=2, teichmueller_time=380, seed=5)
            sage: b = p.lyapunov_exponents_H_minus(nb_experiments=2, teichmueller_time=380, seed=5)
            sage: a == b
            True
            sage: p.lyapunov_exponents_H_minus(nb_vectors=1)
            Traceback (most recent call last):
            ...
            ValueError: nb_vectors can not be given: the whole H^- spectrum is computed
            sage: p.lyapunov_exponents_H_minus(zero_test=True)
            Traceback (most recent call last):
            ...
            NotImplementedError: zero_test is not implemented for H^-: the exponents are computed through a character
        """
        from surface_dynamics.interval_exchanges.lyapunov_exponents import _warn_nb_iterations_alone
        _warn_nb_iterations_alone(nb_iterations, teichmueller_time)
        if self._flips:
            raise NotImplementedError("Lyapunov exponents not implemented for permutations with flips")
        if nb_vectors is not None:
            raise ValueError("nb_vectors can not be given: the whole H^- spectrum is computed")
        if zero_test:
            raise NotImplementedError("zero_test is not implemented for H^-: the exponents are computed "
                                      "through a character")

        # we know that the double cover gives rise to two characters. We need to
        # find the one corresponding to H^-. We just pick the one which is not
        # constantly 1 and correspond to H^+.
        c = self.orientation_cover()
        c0,c1 = c._real_characters()[0]
        i0 = (-1 in c0)
        i1 = (-1 in c1)
        if i0 and i1:
            raise RuntimeError("not a generalized permutation")
        elif i0:
            character = c0
        elif i1:
            character = c1
        else:
            raise RuntimeError("trouble with permutation={}".format(self))

        # with one character, the exponents come as a list of one list
        res = c._lyapunov_exponents_H_plus(
                    nb_vectors=None, nb_experiments=nb_experiments,
                    nb_iterations=nb_iterations, output_file=output_file,
                    return_speed=return_speed, isotypic_decomposition=character,
                    return_char=False, verbose=verbose, floating_point=True, seed=seed,
                    return_error=return_error, teichmueller_time=teichmueller_time,
                    orthogonalization_time=orthogonalization_time,
                    orthogonalization=orthogonalization,
                    return_covariance=return_covariance, zero_test=False,
                    unit_character=character)
        outputs = list(res) if isinstance(res, tuple) else [res]
        # the outputs are the speed, the exponents, the errors and the
        # covariance, each one only when asked; the exponents and the errors
        # are lists of one list. The covariance of a single character is
        # already that of the list.
        position = 1 if return_speed else 0
        outputs[position] = outputs[position][0]
        if return_error:
            outputs[position + 1] = outputs[position + 1][0]
        return tuple(outputs) if len(outputs) > 1 else outputs[0]


class FlippedLabelledPermutationIET(FlippedPermutationIET, LabelledPermutationIET):
    r"""
    Flipped labelled permutation from iet.

    EXAMPLES::

        sage: from surface_dynamics import *

    Reducibility testing (does not depends of flips)::

        sage: p = iet.Permutation('a b c', 'c b a',flips='a')
        sage: p.is_irreducible()
        True
        sage: q = iet.Permutation('a b c d', 'b a d c', flips='bc')
        sage: q.is_irreducible()
        False

    Rauzy movability and Rauzy move::

        sage: p = iet.Permutation('a b c', 'c b a',flips='a')
        sage: p
        -a  b  c
         c  b -a
        sage: p.rauzy_move(1)
        -c -a  b
        -c  b -a
        sage: p.rauzy_move(0)
        -a  b  c
         c -a  b

    Rauzy diagrams::

        sage: d = iet.RauzyDiagram('a b c d','d a b c',flips='a')
    """
    def reduced(self):
        r"""
        The associated reduced permutation.

        OUTPUT:

        permutation -- the associated reduced permutation

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c','c b a',flips='a')
            sage: q = iet.Permutation('a b c','c b a',flips='a',reduced=True)
            sage: p.reduced() == q
            True
        """
        from surface_dynamics.interval_exchanges.reduced import FlippedReducedPermutationIET

        return FlippedReducedPermutationIET(
            intervals=self.list(flips=False),
            flips=self.flips(),
            alphabet=self.alphabet(),
            reduced=True)

    def rauzy_diagram(self, **kargs):
        r"""
        Returns the Rauzy diagram associated to this permutation.

        For more information, try help(iet.RauzyDiagram)

        OUTPUT:

        RauzyDiagram -- the Rauzy diagram of self

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c', 'c b a',flips='a')
            sage: p.rauzy_diagram()
            Rauzy diagram with 3 permutations
        """
        return FlippedLabelledRauzyDiagram(self, **kargs)

class FlippedLabelledPermutationLI(FlippedPermutationLI, LabelledPermutationLI):
    r"""
    Flipped labelled quadratic (or generalized) permutation.

    EXAMPLES::

            sage: from surface_dynamics import *

    Rauzy movability and Rauzy move::

        sage: p = iet.GeneralizedPermutation('a a b b c c', 'd d', flips='d')
        sage: p.has_rauzy_move(0)
        False
        sage: p.has_rauzy_move(1)
        True
        sage: p = iet.GeneralizedPermutation('a a b','b c c',flips='c')
        sage: p.has_rauzy_move(0)
        True
        sage: p.has_rauzy_move(1)
        True
    """
    def reduced(self):
        r"""
        The associated reduced permutation.

        OUTPUT:

        permutation -- the associated reduced permutation

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a a','b b c c',flips='a')
            sage: q = iet.GeneralizedPermutation('a a','b b c c',flips='a',reduced=True)
            sage: p.reduced() == q
            True
        """
        from surface_dynamics.interval_exchanges.reduced import FlippedReducedPermutationLI

        return FlippedReducedPermutationLI(
            intervals=self.list(flips=False),
            flips=self.flips(),
            alphabet=self.alphabet(),
            reduced=True)

    def right_rauzy_move(self, winner):
        r"""
        Perform a Rauzy move on the right (the standard one).

        INPUT:

        - ``winner`` - either 'top' or 'bottom' ('t' or 'b' for short)

        OUTPUT:

        permutation -- the Rauzy move of self

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a a b','b c c',flips='c')
            sage: p.right_rauzy_move(0)
             a  a  b
            -c  b -c
            sage: p.right_rauzy_move(1)
             a  a
            -b -c -b -c

        ::

            sage: p = iet.GeneralizedPermutation('a b b','c c a',flips='ab')
            sage: p.right_rauzy_move(0)
             a -b  a -b
             c  c
            sage: p.right_rauzy_move(1)
             b -a  b
             c  c -a
        """
        result = copy(self)

        winner_letter = result._labels[winner][-1]
        winner_flip = result._flips[winner][-1]

        loser_letter = result._labels[1-winner].pop(-1)
        loser_flip = result._flips[1-winner].pop(-1)

        if loser_letter in result._labels[winner]:
            loser_twin = result._labels[winner].index(loser_letter)
            result._flips[winner][loser_twin] = loser_flip*winner_flip
        else:
            loser_twin = result._labels[1-winner].index(loser_letter)
            result._flips[1-winner][loser_twin] = loser_flip*winner_flip

        if winner_letter in result._labels[winner][:-1]:
            loser_to = result._labels[winner].index(winner_letter)
            if winner_flip == -1: loser_to += 1
            result._labels[winner].insert(loser_to, loser_letter)
            result._flips[winner].insert(loser_to, loser_flip*winner_flip)
        else:
            loser_to = result._labels[1-winner].index(winner_letter)
            if loser_flip == 1: loser_to += 1
            result._labels[1-winner].insert(loser_to, loser_letter)
            result._flips[1-winner].insert(loser_to, loser_flip*winner_flip)

        return result

    def left_rauzy_move(self, winner):
        r"""
        Perform a Rauzy move on the left.

        INPUT:

        - ``winner`` - either 'top' or 'bottom' ('t' or 'b' for short)

        OUTPUT:

        -- a permutation

        EXAMPLES::

            sage: from surface_dynamics import *

        ::

            sage: p = iet.GeneralizedPermutation('a a b','b c c')
            sage: p.left_rauzy_move(0)
            a a b b
            c c
            sage: p.left_rauzy_move(1)
            a a b
            b c c

        ::

            sage: p = iet.GeneralizedPermutation('a b b','c c a')
            sage: p.left_rauzy_move(0)
            a b b
            c c a
            sage: p.left_rauzy_move(1)
            b b
            c c a a
        """
        result = copy(self)

        winner_letter = result._labels[winner][0]
        loser_letter = result._labels[1-winner].pop(0)

        if winner_letter in result._labels[winner][1:]:
            loser_to = result._labels[winner][1:].index(winner_letter)+2
            result._labels[winner].insert(loser_to, loser_letter)

        else:
            loser_to = result._labels[1-winner].index(winner_letter)
            result._labels[1-winner].insert(loser_to, loser_letter)

        return result

    def rauzy_diagram(self, **kargs):
        r"""
        Returns the associated Rauzy diagram.

        For more information, try help(RauzyDiagram)

        OUTPUT :

        -- a RauzyDiagram

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.GeneralizedPermutation('a b b a', 'c d c d')
            sage: d = p.rauzy_diagram()
        """
        return FlippedLabelledRauzyDiagram(self, **kargs)

class LabelledRauzyDiagram(RauzyDiagram):
    r"""
    Template for Rauzy diagrams of labelled permutations.

        ...DO NOT USE...
    """
    class Path(RauzyDiagram.Path):
        r"""
        Path in Labelled Rauzy diagram.
        """
        def matrix(self):
            r"""
            Returns the matrix associated to a path.

            The matrix associated to a Rauzy induction, is the linear
            application that allows to recover the lengths of self from the
            lengths of the induced.

            OUTPUT:

            matrix -- a square matrix of integers

            EXAMPLES::

                sage: from surface_dynamics import *

                sage: p = iet.Permutation('a1 a2','a2 a1')
                sage: d = p.rauzy_diagram()
                sage: g = d.path(p,'top')
                sage: g.matrix()
                [1 0]
                [1 1]
                sage: g = d.path(p,'bottom')
                sage: g.matrix()
                [1 1]
                [0 1]

            ::

                sage: p = iet.Permutation('a b c','c b a')
                sage: d = p.rauzy_diagram()
                sage: g = d.path(p)
                sage: g.matrix() == identity_matrix(3)
                True
                sage: g = d.path(p,'top')
                sage: g.matrix()
                [1 0 0]
                [0 1 0]
                [1 0 1]
                sage: g = d.path(p,'bottom')
                sage: g.matrix()
                [1 0 1]
                [0 1 0]
                [0 0 1]
            """
            return self.composition(self._parent.edge_to_matrix)

        def interval_substitution(self):
            r"""
            Returns the substitution of intervals obtained.

            OUTPUT:

            WordMorphism -- the word morphism corresponding to the interval

            EXAMPLES::

                sage: from surface_dynamics import *

                sage: p = iet.Permutation('a b','b a')
                sage: r = p.rauzy_diagram()
                sage: p0 = r.path(p,0)
                sage: s0 = p0.interval_substitution()
                sage: print(s0)
                a->a, b->ba
                sage: p1 = r.path(p,1)
                sage: s1 = p1.interval_substitution()
                sage: print(s1)
                a->ab, b->b
                sage: (p0 + p1).interval_substitution() == s1 * s0
                True
                sage: (p1 + p0).interval_substitution() == s0 * s1
                True
            """
            return self.right_composition(self._parent.edge_to_interval_substitution)

        def orbit_substitution(self):
            r"""
            Returns the substitution on the orbit of the left extremity.

            OUTPUT:

            WordMorphism -- the word morphism corresponding to the orbit

            EXAMPLES::

                sage: from surface_dynamics import *

                sage: p = iet.Permutation('a b','b a')
                sage: d = p.rauzy_diagram()
                sage: g0 = d.path(p,'top')
                sage: s0 = g0.orbit_substitution()
                sage: print(s0)
                a->ab, b->b
                sage: g1 = d.path(p,'bottom')
                sage: s1 = g1.orbit_substitution()
                sage: print(s1)
                a->a, b->ab
                sage: (g0 + g1).orbit_substitution() == s0 * s1
                True
                sage: (g1 + g0).orbit_substitution() == s1 * s0
                True
            """
            return self.composition(self._parent.edge_to_orbit_substitution)

        substitution = orbit_substitution  # standard name
        dual_substitution = interval_substitution  # standard name

        def is_full(self) -> bool:
            r"""
            Tests the fullness.

            A path is full if all intervals win at least one time.

            OUTPUT:

            boolean -- True if the path is full and False else

            EXAMPLES::

                sage: from surface_dynamics import *

                sage: p = iet.Permutation('a b c','c b a')
                sage: r = p.rauzy_diagram()
                sage: g0 = r.path(p,'t','b','t')
                sage: g1 = r.path(p,'b','t','b')
                sage: g0.is_full()
                False
                sage: g1.is_full()
                False
                sage: (g0 + g1).is_full()
                True
                sage: (g1 + g0).is_full()
                True
            """
            return set(self._parent.letters()) == set(self.winners())

        def self_similar_iet(self, name='a'):
            r"""
            Return the self-similar interval exchange transformation associated to this path

            INPUT:

            - ``name`` - an optional name for the generator of the number field

            EXAMPLES::

                sage: from surface_dynamics import *

            The golden rotation::

                sage: p = iet.Permutation('a b', 'b a')
                sage: R = p.rauzy_diagram()
                sage: g = R.path(p, 't', 'b')
                sage: T = g.self_similar_iet()
                sage: T.lengths().parent()
                Vector space of dimension 2 over Number Field ...
                sage: T.lengths().n()
                (1.00000000000000, 1.61803398874989)

            An example from Do-Schmidt::

                sage: code = [1,0,1,0,1,0,0,0,1,0,0,1,1,1,0,0,0,0,1,1,1,1,1,0,0,0,0,0,1,1,1,0]
                sage: p = iet.Permutation([0,1,2,3,4,5,6],[6,5,4,3,2,1,0])
                sage: R = p.rauzy_diagram()
                sage: g = R.path(p, *code)
                sage: T = g.self_similar_iet()
                sage: T.sah_arnoux_fathi_invariant()
                (0, 0, 0)
            """
            if not self.is_loop() or not self.is_full():
                raise ValueError("the path must be a full loop")

            from sage.rings.qqbar import AA
            from sage.rings.number_field.number_field import NumberField
            m = self.matrix()
            poly = m.charpoly()
            l = max(poly.roots(AA, False))
            K = NumberField(l.minpoly(), name=name, embedding=l)
            a = K.gen()
            lengths = (m - a).right_kernel().basis()[0]
            if any(x <= 0 for x in lengths):
                raise RuntimeError("wrong Perron-Frobenius eigenvector: {}".format(lengths))

            # NOTE: the above code makes "lengths" with parent being the right kernel (that is
            # a submodule of R^d)
            lengths = lengths.parent().ambient_vector_space()(lengths)

            from .iet import IntervalExchangeTransformation
            return IntervalExchangeTransformation(self.start(), lengths)

    def edge_to_interval_substitution(self, p=None, edge_type=None):
        r"""
        Returns the interval substitution associated to an edge

        OUTPUT:

        WordMorphism -- the WordMorphism corresponding to the edge

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c','c b a')
            sage: r = p.rauzy_diagram()
            sage: print(r.edge_to_interval_substitution(None,None))
            a->a, b->b, c->c
            sage: print(r.edge_to_interval_substitution(p,0))
            a->a, b->b, c->ca
            sage: print(r.edge_to_interval_substitution(p,1))
            a->ac, b->b, c->c
        """
        if p is None and edge_type is None:
            return WordMorphism(dict((a,[a]) for a in self.letters()))

        function_name = self._edge_types[edge_type][0] + '_interval_substitution'
        if not hasattr(self._element_class,function_name):
            return WordMorphism(dict((a,[a]) for a in self.letters()))

        arguments = self._edge_types[edge_type][1]

        return getattr(p,function_name)(*arguments)

    def edge_to_orbit_substitution(self, p=None, edge_type=None):
        r"""
        Returns the interval substitution associated to an edge

        OUTPUT:

        WordMorphism -- the word morphism corresponding to the edge

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c','c b a')
            sage: r = p.rauzy_diagram()
            sage: print(r.edge_to_orbit_substitution(None,None))
            a->a, b->b, c->c
            sage: print(r.edge_to_orbit_substitution(p,0))
            a->ac, b->b, c->c
            sage: print(r.edge_to_orbit_substitution(p,1))
            a->a, b->b, c->ac

        TESTS::

            sage: from surface_dynamics import *

            sage: pi0 = iet.Permutation('A1 A2 B', 'B A1 A2')
            sage: G = pi0.rauzy_diagram()
            sage: s1 = G.edge_to_orbit_substitution(pi0,0)
            sage: s1.domain().alphabet()
            {'A1', 'A2', 'B'}
            sage: s1.codomain().alphabet()
            {'A1', 'A2', 'B'}
        """
        if p is None and edge_type is None:
            return WordMorphism(dict((a,[a]) for a in self.letters()))

        function_name = self._edge_types[edge_type][0] + '_orbit_substitution'

        if not hasattr(self._element_class,function_name):
            return WordMorphism(dict((a,[a]) for a in self.letters()))

        arguments = self._edge_types[edge_type][1]
        return getattr(p,function_name)(*arguments)

    def full_loop_iterator(self, start=None, max_length=1):
        r"""
        Returns an iterator over all full path starting at start.

        INPUT:

        - ``start`` - the start point

        - ``max_length`` - a limit on the length of the paths

        OUTPUT:

        iterator -- iterator over full loops

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b','b a')
            sage: r = p.rauzy_diagram()
            sage: for g in r.full_loop_iterator(p,2):
            ....:     print("%s\n*****" % g.matrix())
            [1 1]
            [1 2]
            *****
            [2 1]
            [1 1]
            *****
        """
        g = self.path(start)

        ifull = (x for x in self._all_path_extension(g, max_length)
                 if x.is_loop() and x.is_full())

        return map(copy, ifull)

    def full_nloop_iterator(self, start=None, length=1):
        r"""
        Returns an iterator over all full loops of given length.

        INPUT:

        - ``start`` - the initial permutation

        - ``length`` - the length to consider

        OUTPUT:

        iterator -- an iterator over the full loops of given length

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b','b a')
            sage: d = p.rauzy_diagram()
            sage: for g in d.full_nloop_iterator(p,2):
            ....:     print("%s\n*****" % g.matrix())
            [1 1]
            [1 2]
            *****
            [2 1]
            [1 1]
            *****
        """
        g = self.path(start)

        ifull = (x for x in self._all_npath_extension(g, length)
                 if x.is_loop() and x.is_full())

        return map(copy, ifull)

    def _permutation_to_vertex(self, p):
        r"""
        Translation of a labelled permutation to a vertex

        INPUT:

        - ``p`` - a labelled Permutation

        TESTS::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c','c b a')
            sage: r = p.rauzy_diagram()
            sage: p in r   #indirect doctest
            True
        """
        return (
        tuple(p._labels[0]),tuple(p._labels[1]),
        tuple(p._twin[0]),tuple(p._twin[1]))

    def _set_element(self,data):
        r"""
        Sets self._element with data

        TESTS::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c','c b a')
            sage: r = p.rauzy_diagram()
            sage: r[p][0] == p.rauzy_move(0)   #indirect doctest
            True
            sage: r[p][1] == p.rauzy_move(1)   #indirect doctest
            True
        """
        self._element._labels = [list(data[0]), list(data[1])]
        self._element._twin = [list(data[2]), list(data[3])]

class FlippedLabelledRauzyDiagram(FlippedRauzyDiagram, LabelledRauzyDiagram):
    r"""
    Rauzy diagram of flipped labelled permutations
    """
    def _permutation_to_vertex(self, p):
        r"""
        Returns what must be stored from p.

        INPUT:

        - ``p`` - a Flipped labelled permutation

        TESTS::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b c','c b a',flips='a')
            sage: r = p.rauzy_diagram()
            sage: p in r   #indirect doctest
            True
        """
        return (tuple(p._labels[0]),tuple(p._labels[1]),
                tuple(p._twin[0]), tuple(p._twin[1]),
                tuple(p._flips[0]), tuple(p._flips[1]))

    def _set_element(self, data):
        r"""
        Returns what the vertex i as a permutation.

        TESTS::

            sage: from surface_dynamics import *

            sage: p = iet.Permutation('a b','b a',flips='a')
            sage: r = p.rauzy_diagram()
            sage: p in r   #indirect doctest
            True
        """
        self._element._labels = [list(data[0]), list(data[1])]
        self._element._twin = [list(data[2]), list(data[3])]
        self._element._flips = [list(data[4]), list(data[5])]
