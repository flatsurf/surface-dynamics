r"""
Some utility function for representations of finite groups

Most of the functions are just GAP wrappers.
"""
# *************************************************************************
# Copyright (C) 2015-2016 Charles Fougeron <charlesfougeron@gmail.com>
#                         Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
# *************************************************************************

from sage.rings.all import ZZ
from sage.libs.gap.libgap import libgap
import numpy as np


def real_characters(G):
    r"""
    Return a pair ``(table of characters, character degrees)`` for the
    group ``G``.

    OUTPUT:

    - table of characters - a list of characters. Each character is represented
      as the list of its values on conjugacy classes. The order of conjugacy
      classes is the same as the one returned by GAP. The characters come in
      the order GAP lists them, which may differ between GAP versions.

    - degrees - the list of degrees of the characters

    EXAMPLES::

        sage: from surface_dynamics.misc.group_representation import real_characters
        sage: T, deg = real_characters(AlternatingGroup(5))
        sage: sorted(T, key=str)
        [(1, 1, 1, 1, 1),
         (3, -1, 0, -E(5) - E(5)^4, -E(5)^2 - E(5)^3),
         (3, -1, 0, -E(5)^2 - E(5)^3, -E(5) - E(5)^4),
         (4, 0, 1, -1, -1),
         (5, 1, -1, 0, 0)]
        sage: set(parent(x) for chi in T for x in chi)
        {Universal Cyclotomic Field}
        sage: sorted(deg)
        [1, 3, 3, 4, 5]

        sage: T, deg = real_characters(CyclicPermutationGroup(6))
        sage: T
        [(1, 1, 1, 1, 1, 1),
         (1, -1, 1, -1, 1, -1),
         (2, -1, -1, 2, -1, -1),
         (2, 1, -1, -2, -1, 1)]
        sage: deg
        [1, 1, 1, 1]
    """
    from sage.rings.universal_cyclotomic_field import UniversalCyclotomicField

    G = libgap(G)
    UCF = UniversalCyclotomicField()
    n = G.ConjugacyClasses().Length()
    Tgap = G.CharacterTable().Irr()
    degrees = [chi.Degree().sage() for chi in Tgap]
    Tgap = [tuple(UCF(chi[j]) for j in range(n)) for chi in Tgap]

    real_T = []
    real_degrees = []
    seen = set()
    for i, chi in enumerate(Tgap):
        if chi in seen:
            continue

        real_degrees.append(degrees[i])
        if all(x.is_real() for x in chi):
            real_T.append(chi)
            seen.add(chi)
        else:
            seen.add(chi)
            chi_bar = tuple(z.conjugate() for z in chi)
            seen.add(chi_bar)
            real_T.append(tuple(chi[j] + chi[j].conjugate() for j in range(n)))

    return (real_T, real_degrees)


def conjugacy_class_matrix(cl, d):
    r"""
    Return the matrix associated to a given conjugacy class of a permutation
    group.

    The result is a `d \times d` matrix that is invariant under conjugation by
    the group action on `\ZZ^d`. It is used to produce the projection matrices
    on the isotypic subspaces.

    EXAMPLES::

        sage: from surface_dynamics.misc.group_representation import conjugacy_class_matrix

        sage: G = QuaternionGroup()
        sage: Ggap = libgap(G)
        sage: cls = Ggap.ConjugacyClasses()
        sage: m = conjugacy_class_matrix(cls[2], 8)
        sage: m
        [0 0 1 0 0 0 0 0]
        [0 0 0 1 0 0 0 0]
        [1 0 0 0 0 0 0 0]
        [0 1 0 0 0 0 0 0]
        [0 0 0 0 0 0 1 0]
        [0 0 0 0 0 0 0 1]
        [0 0 0 0 1 0 0 0]
        [0 0 0 0 0 1 0 0]

        sage: for cl in cls:
        ....:      m = conjugacy_class_matrix(cl, 8)
        ....:      for g in G:
        ....:          g = g.matrix()
        ....:          assert g*m*~g == m

        sage: A = AlternatingGroup(5)
        sage: Agap = libgap(A)
        sage: Ggap = Agap.Action(Agap)
        sage: gens = libgap.GeneratorsOfGroup(Ggap).sage()
        sage: G = PermutationGroup(gens)
        sage: cls = Ggap.ConjugacyClasses()
        sage: for cl in cls:
        ....:      m = conjugacy_class_matrix(cls[2], 60)
        ....:      for _ in range(20):
        ....:           g = G.random_element().matrix()
        ....:           assert g*m*~g == m
    """
    res = [[0] * d for _ in range(d)]

    for p in cl.AsList():
        p = [i - 1 for i in libgap.ListPerm(p, d).sage()]
        for k in range(d):
            res[k][p[k]] += 1

    from sage.matrix.constructor import matrix
    return matrix(ZZ, res)


def regular_conjugacy_class_matrix(cl, G):
    r"""
    Return the matrix of the conjugacy class ``cl`` associated to the regular
    representation of ``G``.
    """
    Glist = G.AsList()

    d = G.Size().sage()

    res = [[0]*d for _ in range(d)]
    for p in cl.AsList():
        p = libgap.Permutation(p, Glist, libgap.OnRight)
        p = libgap.ListPerm(p, d)
        for k in range(d):
            res[k][p[k] - 1] += 1

    from sage.matrix.constructor import matrix
    return matrix(ZZ, res)


def isotypic_projection_matrix(G, d, chi, deg, conj_mats=None, floating_point=False):
    r"""
    Return an isotypic projection matrix

    INPUT:

    - ``G`` -- a permutation group

    - ``d`` -- (integer) the domain of the group is `\{1, 2, \ldots, d\}`

    - ``chi`` -- (tuple) real or complex character

    - ``deg`` -- (integer) degree of the character

    - ``conj_mats`` -- (optional list) matrices of the conjugacy classes

    - ``floating_point`` -- whether to return matrices with floating point entries instead
                   of elements in the cyclotomic field

    Recall the formula for the projection as given in Theorem 8 in [Ser67]_. If
    `G` is a permutation group, then

    .. MATH::

        \pi_\chi = \sum_{g \in G} \overline_{\chi(g)} g

    EXAMPLES::

        sage: from surface_dynamics.misc.group_representation import real_characters, isotypic_projection_matrix
        sage: G = AlternatingGroup(5)
        sage: T,deg = real_characters(G)
        sage: i = T.index((1, 1, 1, 1, 1))
        sage: isotypic_projection_matrix(G, 5, T[i], deg[i])
        [1/5 1/5 1/5 1/5 1/5]
        [1/5 1/5 1/5 1/5 1/5]
        [1/5 1/5 1/5 1/5 1/5]
        [1/5 1/5 1/5 1/5 1/5]
        [1/5 1/5 1/5 1/5 1/5]
        sage: j = T.index((4, 0, 1, -1, -1))
        sage: isotypic_projection_matrix(G, 5, T[j], deg[j])
        [ 4/5 -1/5 -1/5 -1/5 -1/5]
        [-1/5  4/5 -1/5 -1/5 -1/5]
        [-1/5 -1/5  4/5 -1/5 -1/5]
        [-1/5 -1/5 -1/5  4/5 -1/5]
        [-1/5 -1/5 -1/5 -1/5  4/5]
        sage: isotypic_projection_matrix(G, 5, T[j], deg[j], floating_point=True)
        array([[ 0.8, -0.2, -0.2, -0.2, -0.2],
               [-0.2,  0.8, -0.2, -0.2, -0.2],
               [-0.2, -0.2,  0.8, -0.2, -0.2],
               [-0.2, -0.2, -0.2,  0.8, -0.2],
               [-0.2, -0.2, -0.2, -0.2,  0.8]])
        sage: all(isotypic_projection_matrix(G, 5, T[k], deg[k]).is_zero()
        ....:     for k in range(len(T)) if k not in (i, j))
        True

        sage: sum(isotypic_projection_matrix(G, 5, T[k], deg[k]) for k in range(len(T))).is_one()
        True
    """
    from sage.matrix.special import zero_matrix
    res = zero_matrix(d)

    Ggap = libgap(G)

    for t, cl in enumerate(Ggap.ConjugacyClasses()):
        if conj_mats is None:
            m = conjugacy_class_matrix(cl, d)
        else:
            m = conj_mats[t]
        if floating_point:
            res += np.float64(chi[t]) * m.numpy()
        else:
            res += chi[t] * m

    if floating_point:
            return int(deg) * res / int(G.cardinality())
    else:
            return deg * res / G.cardinality()


def real_isotypic_projection_matrices(G, d):
    r"""
    Return the real projections

    EXAMPLES::

        sage: from surface_dynamics.misc.group_representation import real_isotypic_projection_matrices

        sage: G = AlternatingGroup(5)
        sage: mats = real_isotypic_projection_matrices(G, 6)
        sage: sum(mats).is_one()
        True

        sage: G = CyclicPermutationGroup(6)
        sage: mats = real_isotypic_projection_matrices(G, 6)
        sage: sum(mats).is_one()
        True

        sage: G = QuaternionGroup()
        sage: mats = real_isotypic_projection_matrices(G, 8)
        sage: sum(mats).is_one()
        True
    """
    return [isotypic_projection_matrix(G, d, chi, deg)
            for chi, deg in zip(*real_characters(G))]


def orbitals(perms, n):
    r"""
    Return the orbitals of the transitive group generated by ``perms`` on
    `\{0, 1, \ldots, n - 1\}`, its orbits on the pairs of points.

    INPUT:

    - ``perms`` -- a non-empty list of permutations of `\{0, 1, \ldots, n -
      1\}`, each given as the list of its images

    - ``n`` -- a positive integer

    OUTPUT: a pair ``(orb, reps)``. ``orb`` is the `n \times n` integer
    array whose entry ``orb[a, b]`` is the label of the orbital of the pair
    ``(a, b)``; the labels `0, 1, \ldots, r - 1`, `r` the rank of the
    action, are given in the order of the first appearance of the orbitals
    in the row `0`, which meets all of them, so that the label `0` is the
    diagonal. ``reps[i]`` is the first point `j` with ``orb[0, j] == i``.

    The adjacency matrices of the orbitals span the commutant of the
    permutation representation, of dimension `r`.

    EXAMPLES::

        sage: from surface_dynamics.misc.group_representation import orbitals
        sage: orb, reps = orbitals([[1, 2, 3, 0]], 4)
        sage: orb
        array([[0, 1, 2, 3],
               [3, 0, 1, 2],
               [2, 3, 0, 1],
               [1, 2, 3, 0]])
        sage: reps
        [0, 1, 2, 3]

    The symmetric group is 2-transitive: two orbitals::

        sage: orb, reps = orbitals([[1, 0, 2, 3], [1, 2, 3, 0]], 4)
        sage: orb
        array([[0, 1, 1, 1],
               [1, 0, 1, 1],
               [1, 1, 0, 1],
               [1, 1, 1, 0]])
        sage: reps
        [0, 1]

    TESTS::

        sage: orbitals([[1, 0, 2]], 3)
        Traceback (most recent call last):
        ...
        ValueError: the group is not transitive
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    n = int(n)
    pairs = np.arange(n * n)
    a, b = np.divmod(pairs, n)
    sources = []
    targets = []
    for p in perms:
        p = np.asarray(p, dtype=np.int64)
        sources.append(pairs)
        targets.append(p[a] * n + p[b])
    sources = np.concatenate(sources)
    targets = np.concatenate(targets)
    graph = coo_matrix((np.ones(len(sources)), (sources, targets)), shape=(n * n, n * n))
    nb, component = connected_components(graph, directed=True, connection='weak')
    # relabel the components by their first appearance, row after row
    _, first = np.unique(component, return_index=True)
    relabel = np.empty(nb, dtype=np.int64)
    relabel[np.argsort(first)] = np.arange(nb)
    orb = relabel[component].reshape(n, n)
    labels, reps = np.unique(orb[0], return_index=True)
    if len(labels) != nb:
        raise ValueError("the group is not transitive")
    return orb, [int(j) for j in reps]


def _orbital_multiplication(orb, reps, y, side):
    r"""
    Return the matrix of the multiplication by the element ``y`` of the
    orbital algebra, on the left (``side='left'``) or on the right
    (``side='right'``), in the basis of the adjacency matrices `A_i` of the
    orbitals.

    The coefficient of `A_k` in an element of the algebra is its entry
    ``(0, reps[k])``, so that the coefficient of `A_k` in `A_i A_j` is the
    number of points `m` with ``orb[0, m] == i`` and ``orb[m, reps[k]] ==
    j``: both matrices come from the rows of the points `m`, with no
    structure constants stored. A row vector of coefficients `x` gives `y x`
    as ``x @ L`` and `x y` as ``x @ R``.
    """
    r = len(reps)
    columns = orb[:, reps]
    row = orb[0]
    k = np.arange(r)[None, :]
    if side == 'left':
        index = columns * r + k
        weights = np.broadcast_to(y[row][:, None], columns.shape)
    else:
        index = row[:, None] * r + k
        weights = y[columns]
    return np.bincount(index.ravel(), weights=weights.ravel(),
                       minlength=r * r).reshape(r, r)


def orbital_idempotents(orb, reps, seed=0x6d6f6e6f):
    r"""
    Return the central primitive idempotents of the real orbital algebra
    given by ``orb`` and ``reps`` (see :func:`orbitals`).

    For a transitive group `G` on `n` points, `H` the stabilizer of a point,
    these are the images `\rho(e_\chi)` in `\RR^n = \RR[G/H]` of the central
    idempotents of the real types of `G` (a complex character with its
    conjugate) such that `\chi^H \neq 0`. They are computed from the
    orbitals alone, never from the elements nor the characters of `G`.

    INPUT:

    - ``orb``, ``reps`` -- the orbitals, as returned by :func:`orbitals`

    - ``seed`` -- the seed of the local generator of the coefficients of the
      generic elements; Sage's random state is not used, so that the output
      is the same whatever it is

    OUTPUT: a list of real arrays of length `r`, the coefficients of each
    idempotent on the orbitals, the mean over the points first, then by
    image dimension (`n` times the coefficient of the diagonal) and by the
    coefficients in the order of the labels.

    ALGORITHM:

    With `r = 2` the group is 2-transitive and the idempotents are the mean
    and its complement. Otherwise, in the basis `B_i = A_i / \sqrt{n_i}`,
    `n_i` the size of the orbital `i` in the row `0`, which is orthogonal
    for the trace form: the centre is the common kernel of the commutators
    with two generic elements, which is the centre for generic elements of
    a semisimple algebra; the multiplication by a generic central element is
    a normal operator on the centre, whose eigenvalues are distinct on
    distinct primitive idempotents of the complex centre; the unit splits
    along its eigenvectors, and a pair of complex conjugate eigenvalues
    gives one real idempotent. The cost is `O(n r + r^3)`.

    EXAMPLES:

    The cyclic group of order 4 on itself: four idempotents, the two
    characters of order 4 giving one real type::

        sage: from surface_dynamics.misc.group_representation import orbitals, orbital_idempotents
        sage: orb, reps = orbitals([[1, 2, 3, 0]], 4)
        sage: for e in orbital_idempotents(orb, reps):
        ....:     print(e.round(10) + 0)
        [0.25 0.25 0.25 0.25]
        [ 0.25 -0.25  0.25 -0.25]
        [ 0.5  0.  -0.5  0. ]

    The symmetric group on four points (2-transitive)::

        sage: orb, reps = orbitals([[1, 0, 2, 3], [1, 2, 3, 0]], 4)
        sage: orbital_idempotents(orb, reps)
        [array([0.25, 0.25]), array([ 0.75, -0.25])]

    TESTS:

    A commutative orbital algebra, whose commutators all vanish: the
    symmetric group on the 3-subsets of 8 points (the Johnson scheme
    `J(8, 3)`, of rank 4)::

        sage: from itertools import combinations
        sage: subsets = [frozenset(c) for c in combinations(range(8), 3)]
        sage: index = {s: i for i, s in enumerate(subsets)}
        sage: cycle = [(i + 1) % 8 for i in range(8)]
        sage: transposition = [1, 0, 2, 3, 4, 5, 6, 7]
        sage: gens = [[index[frozenset(g[x] for x in s)] for s in subsets]
        ....:         for g in (cycle, transposition)]
        sage: orb, reps = orbitals(gens, 56)
        sage: [int(round(56 * e[0])) for e in orbital_idempotents(orb, reps)]
        [1, 7, 20, 28]
    """
    n = orb.shape[0]
    r = len(reps)
    mean = np.full(r, 1.0 / n)
    if r == 1:
        return [mean]
    if r == 2:
        return [mean, np.array([1.0 - 1.0 / n, -1.0 / n])]

    sizes = np.bincount(orb[0], minlength=r).astype(float)
    scale = np.sqrt(sizes)

    def multiplication(y, side):
        # in the basis B_i = A_i / sqrt(n_i)
        m = _orbital_multiplication(orb, reps, y / scale, side)
        return m / scale[:, None] * scale[None, :]

    rng = np.random.default_rng(seed)
    y1 = rng.standard_normal(r)
    y2 = rng.standard_normal(r)
    products = [multiplication(y, side) for y in (y1, y2) for side in ('right', 'left')]
    commutators = np.hstack([products[0] - products[1], products[2] - products[3]])
    u, s, _ = np.linalg.svd(commutators)
    # The tolerance is relative to the multiplications, not to the
    # commutators: on a commutative algebra every commutator is zero and
    # their largest singular value is rounding alone.
    tolerance = 1e-9 * max(np.linalg.norm(m, 2) for m in products)
    centre = u[:, s <= tolerance].T
    c = centre.shape[0]

    z = rng.standard_normal(c) @ centre
    action = centre @ multiplication(z, 'left') @ centre.T
    eigenvalues, eigenvectors = np.linalg.eig(action.T)
    # the unit is B_0 = A_0, the diagonal
    weights = np.linalg.solve(eigenvectors, centre[:, 0])

    transpose = orb[reps, 0]
    used = [False] * c
    idempotents = []
    for i in range(c):
        if used[i]:
            continue
        used[i] = True
        group = [i]
        if eigenvalues[i].imag != 0:
            j = min((j for j in range(c) if not used[j]),
                    key=lambda j: abs(eigenvalues[j] - eigenvalues[i].conjugate()))
            used[j] = True
            group.append(j)
        e = ((eigenvectors[:, group] @ weights[group]) @ centre) / scale
        if np.abs(e.imag).max() > 1e-8:
            raise RuntimeError("a complex idempotent of the orbital algebra: "
                               "the eigenvalues are not separated")
        e = e.real
        # e_chi is symmetric: the same coefficient on an orbital and its
        # transpose
        idempotents.append((e + e[transpose]) / 2)

    total = sum(idempotents)
    images = [n * e[0] for e in idempotents]
    if (np.abs(total - (np.arange(r) == 0)).max() > 1e-8
            or any(abs(x - round(x)) > 1e-6 or round(x) < 1 for x in images)):
        raise RuntimeError("the idempotents of the orbital algebra are not separated")

    def is_mean(e):
        return np.abs(e - mean).max() <= 1e-8

    def key(e):
        return (int(round(n * e[0])), tuple(np.round(n * e, 8)))

    means = [e for e in idempotents if is_mean(e)]
    if len(means) != 1:
        # the trivial character has chi^H = 1 for any stabilizer H: the
        # mean is always one of the parts
        raise RuntimeError("the idempotents of the orbital algebra are not separated")
    others = sorted((e for e in idempotents if not is_mean(e)), key=key)
    return means + others
