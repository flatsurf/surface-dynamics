#*****************************************************************************
#       Copyright (C) 2026 Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
#*****************************************************************************
r"""
The parts of the isotypic decomposition of a permutation cover by its
monodromy group, on the torus covers of origamis.
"""

import numpy as np
import pytest

from sage.all import set_random_seed
from sage.libs.gap.libgap import libgap

from surface_dynamics import Origami, origamis, iet


def coset_origami(group, subgroup, r, u):
    r"""
    Return the origami of ``group`` acting on the right cosets of
    ``subgroup``, ``r`` and ``u`` (GAP strings) giving its two permutations.
    """
    G = libgap.eval(group)
    H = libgap.Subgroup(G, [libgap.eval(x) for x in subgroup])
    cosets = libgap.RightCosets(G, H)
    hom = libgap.ActionHomomorphism(G, cosets, libgap.OnRight)
    n = int(libgap.Length(cosets))
    perms = [[int(i) for i in libgap.ListPerm(libgap.Image(hom, libgap.eval(x)), n)]
             for x in (r, u)]
    return Origami(*perms)


ORIGAMIS = {
    'H2_3sq': lambda: Origami('(1,2)', '(1,3)'),
    'g5_10sq': lambda: Origami('(1,2)(3,4)(5,6)(7,8)(9,10)', '(2,3)(4,5)(6,7)(8,9)'),
    'cyclic1113': lambda: origamis.CyclicCover([1, 1, 1, 3]),
    'ews': lambda: origamis.EierlegendeWollmilchsau(),
    'S4_12sq': lambda: coset_origami('SymmetricGroup(4)', ['(1,2)'], '(1,2,3,4)', '(1,2,3)'),
}

# the half dimensions in H^1 and the image dimensions in C^N of the parts,
# in their order
PARTS = {
    'H2_3sq': ([1, 1], [1, 2]),
    'g5_10sq': ([1, 0, 1, 1, 1, 1], [1, 1, 2, 2, 2, 2]),
    'cyclic1113': ([1, 0, 0, 0, 3], [1, 1, 1, 1, 8]),
    'ews': ([1, 0, 0, 0, 2], [1, 1, 1, 1, 4]),
    'S4_12sq': ([1, 1, 1, 2], [1, 2, 3, 6]),
}


def torus_cover(name):
    o = ORIGAMIS[name]()
    return iet.Permutation('a b', 'b a').cover([o.r(), o.u()])


@pytest.mark.parametrize('name', sorted(ORIGAMIS))
def test_parts(name):
    c = torus_cover(name)
    parts = c._monodromy_parts()
    half_dimensions, images = PARTS[name]
    assert [k for _, k in parts] == half_dimensions
    assert [int(round(np.trace(E))) for E, _ in parts] == images
    assert sum(half_dimensions) == c.genus()
    N = c.degree()
    assert np.allclose(sum(E for E, _ in parts), np.identity(N))
    assert np.allclose(parts[0][0], np.full((N, N), 1 / N))


@pytest.mark.parametrize('name', ['g5_10sq', 'S4_12sq'])
def test_random_seed(name):
    set_random_seed(1)
    first = torus_cover(name)._monodromy_parts()
    set_random_seed(2)
    second = torus_cover(name)._monodromy_parts()
    assert len(first) == len(second)
    for (E, k), (F, l) in zip(first, second):
        assert k == l
        assert np.allclose(E, F, rtol=0, atol=1e-12)


def test_regular_cover():
    c = torus_cover('ews')
    nb_parts = len(c._monodromy_parts())
    monodromy = c._monodromy_projectors(list(range(nb_parts)))[0]
    deck = c.isotypic_projectors()[0]
    assert len(monodromy) == len(deck) == 5
    for P in monodromy:
        assert sum(np.allclose(P, D) for D in deck) == 1
    for D in deck:
        assert sum(np.allclose(P, D) for P in monodromy) == 1


@pytest.mark.parametrize('name', ['g5_10sq', 'cyclic1113', 'S4_12sq'])
def test_part_characters(name):
    c = torus_cover(name)
    table = c._real_characters('monodromy')[0]
    characters = c._monodromy_part_characters()
    assert len(characters) == len(c._monodromy_parts())
    assert len(set(characters)) == len(characters)
    for chi in characters:
        assert chi in table
    for i, chi in enumerate(characters):
        assert c._selected_characters(chi, 'monodromy') == [i]


def test_character_without_part():
    c = torus_cover('H2_3sq')
    table = c._real_characters('monodromy')[0]
    sign = [chi for chi in table if chi[0] == 1 and chi not in c._monodromy_part_characters()]
    assert len(sign) == 1
    lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=sign[0], isotypic_group='monodromy',
                                       nb_experiments=1, teichmueller_time=100, seed=1)
    assert lexp == [[]]
    lexp = c.lyapunov_exponents_H_plus(isotypic_decomposition=sign[0], isotypic_group='monodromy',
                                       return_char=True, nb_experiments=1, teichmueller_time=100,
                                       seed=1)
    assert lexp == [([], sign[0])]
