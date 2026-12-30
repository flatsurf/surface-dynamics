r"""
List of common origamis

Usage
=====

To see a list of all origami constructors, type "origamis." or "pillowcases."
and then press the tab key. The documentation for each constructor includes
information about each origami, which provides a useful reference.

Organization
============

The constructors available in this database are organized as follows

- :meth:`Escalators <OrigamiGenerators.Escalator>`
- :meth:`EierlegendeWollmilchsau <OrigamiGenerators.EierlegendeWollmilchsau>`
- :meth:`Podium <OrigamiGenerators.Podium>`
- :meth:`Stair <OrigamiGenerators.Stair>`
- :meth:`ProjectiveLine <OrigamiGenerators.ProjectiveLine>`
- :meth:`RegularOrigami <OrigamiGenerators.RegularOrigami>`
"""
# ****************************************************************************
#       Copyright (C) 2011-2019 Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************

from .origami import Origami
from sage.rings.integer import Integer
from sage.rings.integer_ring import ZZ


class OrigamiGenerators:
    r"""
    Examples of origamis.
    """
    def __repr__(self):
        r"""
        String representation
        """
        return "Origami generators"

    @staticmethod
    def Escalator(n):
        r"""
        Escalator origamis

        The escalator origami has 2n squares and is defined by

        r = (1 2)(3 4) ... (2n-1 2n)
        u = (2 3)(4 5) ... (2n 1)

        EXAMPLES::

            sage: from surface_dynamics import *
            sage: o = origamis.Escalator(3)
            sage: o
            Escalator with 3 steps
            sage: print(str(o))
            (1,2)(3,4)(5,6)
            (1,6)(2,3)(4,5)
            sage: o.veech_group().index()
            3
        """
        lr = [(i,i+1) for i in range(1,2*n+1,2)]
        lu = [(1,2*n)] + [(i,i+1) for i in range(2,2*n,2)]
        positions = [((i+1)//2,i//2) for i in range(2*n)]
        name = "Escalator with %d steps" % n
        o = Origami(lr, lu, positions=positions, name=name)
        return o

    @staticmethod
    def EierlegendeWollmilchsau():
        r"""
        Eierlegende Wollmilchsau origami.

        This origami is associated to the quaternion group and was discovered by
        Gaby Schmithüsen.

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: o = origamis.EierlegendeWollmilchsau()
            sage: o
            Eierlegende Wollmilchsau
            sage: print(str(o))
            (1,2,3,4)(5,6,7,8)
            (1,5,3,7)(2,8,4,6)
            sage: o.veech_group().index()
            1
            sage: o.sum_of_lyapunov_exponents()
            1

            sage: oo = origamis.CyclicCover([1,1,1,1])
            sage: o.is_isomorphic(oo)
            True
        """
        r = [1,2,3,0,5,6,7,4]
        u = [4,7,6,5,2,1,0,3]
        positions = [(0,0),(1,0),(2,0),(3,0),(0,1),(1,1),(2,1),(3,1)]
        name = "Eierlegende Wollmilchsau"
        o = Origami(r, u, check=False, as_tuple=True, positions=positions,
                    name=name)
        return o

    @staticmethod
    def CyclicCover(a, M=None):
        r"""
        Return the Abelian differential associated to the quadruple ``a``

        INPUT:

            - ``a`` - quadruple of integers

            - ``M`` - positive integer (default: None)

        EXAMPLES:

            sage: from surface_dynamics import *

        There are two well known cyclic covers with completely degenerated
        Lyapunov spectrum::

            sage: o = origamis.CyclicCover([1,1,1,1])
            sage: o.sum_of_lyapunov_exponents()
            1

            sage: o = origamis.CyclicCover([1,1,1,3])
            sage: o.sum_of_lyapunov_exponents()
            1

        Some examples with Veech group SL(2,Z) (this happen if and only
        if the entries of the vector is of the form ``[x,x,x,y]``)::

            sage: for a in [[1,1,1,5],[1,1,1,7],[1,3,3,3],[1,1,1,9],[1,1,1,11],[3,3,3,5]]:
            ....:     o = origamis.CyclicCover(a)
            ....:     assert o.veech_group().index() == 1
            ....:     print(o.nb_squares(), o.stratum_component())
            16 H_7(3^4)^c
            20 H_9(4^4)^odd
            20 H_9(4^4)^odd
            24 H_10(5^3, 1^3)^c
            28 H_13(6^4)^odd
            28 H_13(6^4)^odd
        """
        from sage.arith.all import gcd

        if M is None:
            M = sum(a)

        a = list(map(Integer,a))
        if len(a) != 4:
            raise ValueError("a should be of length 4")

        if any(ai % 2 == 0 for ai in a):
            raise ValueError("ai should be odd")

        if gcd([M]+a) != 1:
            raise ValueError("gcd(M,a) should be 1")

        if M % 2:
            raise ValueError("M should be even")

        if sum(a) % M:
            raise ValueError("the sum of ai should be 0 mod M")

        r = [None] * (2*M)
        u = [None] * (2*M)

        # initialize horizontal cylinders
        i = 0
        seen = set([])
        pos = set([0])
        neg = set([])
        while pos or neg:
            # initialize pos 2i and 2i+1
            if pos:
                i = pos.pop()

                seen.add(i)
                r[2*i] = 2*i+1
                r[2*i+1] = (2*(i+a[0]+a[3])) % (2*M)  # sigma_A + sigma_D
                j = (i + a[0] + a[3]) % M
                if j not in seen and j not in pos:
                    pos.add(j)

                u[2*i] = (2*(i-a[3])+1) % (2*M)  # sigma_D^-1
                j = (i-a[3]) % M
                if j not in seen and j not in neg:
                    neg.add(j)
                u[2*i+1] = (2*(i+a[3])) % (2*M)  # sigma_D
                j = (i+a[3]) % M
                if j not in seen and j not in neg:
                    neg.add(j)

            if neg:
                i = neg.pop()
                seen.add(i)
                r[2*i+1] = 2*i
                r[2*i] = (2*(i+a[1]+a[2]) + 1) % (2*M)  # sigma_B + sigma_C
                j = (i+a[1]+a[2]) % M
                if j not in seen and j not in neg:
                    neg.add(j)

                u[2*i] = (2*(i+a[2]) + 1) % (2*M)  # sigma_C
                j = (i+a[2]) % M
                if j not in seen and j not in neg:
                    pos.add(j)
                u[2*i+1] = (2*(i-a[2])) % (2*M)  # sigma_C^-1
                j = (i-a[2]) % M
                if j not in seen and j not in neg:
                    pos.add(j)

        return Origami(r,u,as_tuple=True,name="M_%d(%d,%d,%d,%d)" % (M,a[0],a[1],a[2],a[3]))

    @staticmethod
    def Stair(n):
        r"""
        Stair origamis

        The stair origami with n=2k squares is defined by the permutations

        r = (1 2)(3 4) ... (n-1 n)
        u = (1)(2 3) ... (n-2 n-1)(n)

        The stair origamis with n=2k+1 squares is defined by the permutations

        r = (1 2)(3 4) ... (n-2 n-1)(n)
        u = (1)(2 3) ... (n-1 n-2)

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: o = origamis.Stair(4)
            sage: o
            Stair origami with 4 squares
            sage: print(str(o))
            (1,2)(3,4)
            (1)(2,3)(4)
            sage: o = origamis.Stair(5)
            sage: o
            Stair origami with 5 squares
            sage: print(str(o))
            (1,2)(3,4)(5)
            (1)(2,3)(4,5)
        """
        r = []
        u = [0]

        for i in range(1,n-1,2):
            r.append(i)
            r.append(i-1)
            u.append(i+1)
            u.append(i)

        if n % 2:
            r.append(n-1)
        else:
            r.append(n-1)
            r.append(n-2)
            u.append(n-1)

        positions = [((i+1)//2,i//2) for i in range(n)]
        o = Origami(r, u, as_tuple=True, positions=positions,
                    name="Stair origami with %d squares" % n)
        return o

    @staticmethod
    def Podium(data):
        r"""
        If ``data`` is an integer than the standard podium with ``data`` steps is
        returned. Otherwise, ``data`` should be a weakly decreasing list of integers
        (i.e. a integer partition).

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: o = origamis.Podium([3,3,2,1])
            sage: o
            Podium origami with partition [3, 3, 2, 1]
            sage: print(o)
            (1,2,3)(4,5,6)(7,8)(9)
            (1,4,7,9)(2,5,8)(3,6)
        """
        from sage.combinat.partition import Partition

        if isinstance(data, (int, Integer)):
            p = Partition([i for i in range(data, 0, -1)])
        else:
            p = Partition(data)

        p = Partition(data)
        q = p.conjugate()

        r = []
        positions = []
        i = 0
        for j,jj in enumerate(p):
            r.extend(range(i+1,i+jj))
            r.append(i)
            i += jj
            positions.extend((k,j) for k in range(jj))

        u = [None]*sum(p)
        for j in range(len(q)):
            k = j
            for jj in range(q[j]-1):
                u[k] = k+p[jj]
                k += p[jj]
            u[k] = j

        return Origami(r, u, positions=positions,
                       name="Podium origami with partition %s" % str(p),
                       as_tuple=True)

    @staticmethod
    def ProjectiveLine(p, r=None, u=None):
        r"""
        Return the projective line with action given by the matrices ``r``
        and ``u`` on the projective line over the field with ``p`` elements.

        If ``r`` and ``u`` are None, then r and u are chosen to be

        .. MATH::

            r: z \mapsto z+1   \qquad    u: z \mapsto 1/z

        The monodromy of this origami is included in `PGL(2,\ZZ/p\ZZ)`.

        EXAMPLES::

            sage: from surface_dynamics import *

        By default, the matrix used to generate the projective line origami are
        given by `z -> z+1` and `z -> 1/z` which gives a family of origamis
        which belongs to the strata ``H(2^k)``::

            sage: o = origamis.ProjectiveLine(3); o
            Projective line origami on GF(3)
             r = [1 1]    u = [0 1]
                 [0 1]        [1 0]
            sage: o.stratum()
            H_2(2)
            sage: o.veech_group().index()
            9
            sage: o.sum_of_lyapunov_exponents()
            4/3

            sage: o = origamis.ProjectiveLine(5); o
            Projective line origami on GF(5)
             r = [1 1]    u = [0 1]
                 [0 1]        [1 0]
            sage: o.stratum()
            H_3(2^2)
            sage: o.veech_group().index()
            9
            sage: o.sum_of_lyapunov_exponents()
            5/3

            sage: o = origamis.ProjectiveLine(7); o
            Projective line origami on GF(7)
             r = [1 1]    u = [0 1]
                 [0 1]        [1 0]
            sage: o.stratum()
            H_3(2^2)
            sage: o.veech_group().index()
            45
            sage: o.sum_of_lyapunov_exponents()
            5/3

        Any invertible matrix mod p can be chosen to generate the origami::

            sage: r = matrix([[1,3],[0,1]])
            sage: u = matrix([[1,0],[3,1]])
            sage: o = origamis.ProjectiveLine(5,r,u); o
            Projective line origami on GF(5)
             r = [1 3]    u = [1 0]
                 [0 1]        [3 1]
            sage: o.veech_group().index()
            10
            sage: o.sum_of_lyapunov_exponents()
            9/5
            sage: o.stratum_component()
            H_3(4)^hyp
        """
        from sage.rings.finite_rings.finite_field_constructor import GF
        from sage.groups.matrix_gps.linear import GL
        from sage.modules.free_module import VectorSpace

        p = ZZ(p)
        if not p.is_prime():
            raise ValueError("p (={}) must be a prime number".format(p))

        G = GL(2,GF(p))
        V = VectorSpace(GF(p),2)

        if r is None:
            mr = G([[1,1],[0,1]])
        else:
            mr = G(r)
        if u is None:
            mu = G([[0,1],[1,0]])
        else:
            mu = G(u)

        sr = str(mr).split('\n')
        su = str(mu).split('\n')

        mr = mr
        mu = mu

        if r is None and u is None:
            positions = [(i,0) for i in range(p+1)]
        else:
            positions = None

        r = []
        u = []
        for i in range(p):
            v = V((i,1)) * mr
            if v[1]:
                r.append(int(v[0]/v[1]))
            else:
                r.append(p)

            v = V((i,1)) * mu
            if v[1]:
                u.append(int(v[0]/v[1]))
            else:
                u.append(p)

        v = V((1,0)) * mr
        if v[1]:
            r.append(int(v[0]/v[1]))
        else:
            r.append(p)

        v = V((1,0)) * mu
        if v[1]:
            u.append(int(v[0]/v[1]))
        else:
            u.append(p)

        o = Origami(r, u,
            as_tuple=True,
            positions=positions,
            name="Projective line origami on GF(%d)\n r = %s    u = %s\n     %s        %s" % (p, sr[0], su[0], sr[1], su[1]))
        return o

    @staticmethod
    def Heisenberg(p):
        r"""
        Return the Heisenberg origami.

        EXAMPLES::

            sage: from surface_dynamics import *

            sage: h2 = origamis.Heisenberg(2)
            sage: h2.stratum_component()
            H_3(1^4)^c
            sage: h2.veech_group().index()
            3
            sage: h2.sum_of_lyapunov_exponents()
            2

            sage: h3 = origamis.Heisenberg(3)
            sage: h3.stratum_component()
            H_10(2^9)^even
            sage: h3.veech_group().index()
            1
            sage: h3.sum_of_lyapunov_exponents()
            5

            sage: h5 = origamis.Heisenberg(5)
            sage: h5.stratum_component()
            H_51(4^25)^even
            sage: h5.veech_group().index()
            1
            sage: h5.sum_of_lyapunov_exponents()
            15
        """
        p = ZZ(p)
        if not p.is_prime():
            raise ValueError("p (={}) must be prime".format(p))
        N = p**3  # map (a,b,d) -> a*p**2 + b*p + d
        pp = p*p
        r = [None]*N
        u = [None]*N
        for a in range(p):
            for b in range(p):
                for d in range(p):
                    n = a*pp + b*p + d
                    r[n] = ((a+1) % p)*pp + b*p + d
                    u[n] = a*pp + ((b+1) % p)*p + ((a+d) % p)
        return Origami(r, u, as_tuple=True,
                       name="Heisenberg origami on GF(%d)" % p)

    def ShresthaWang(self):
        r"""
        An origami with Veech group SL(2,Z) that is not normal.

        This is the second example page 9 of https://arxiv.org/abs/1902.08214

        EXAMPLES::

            sage: from surface_dynamics import origamis
            sage: o = origamis.ShresthaWang()
            sage: o.nb_squares()
            16
            sage: o
            (1,2,3,4,5,6)(7,8,9,10,11,12)(13,14)(15,16)
            (1,8,5,15,13,12)(2,16,14,9,6,7)(3,10)(4,11)
            sage: o.stratum_component()
            H_4(2^3)^odd
            sage: o.veech_group().index()
            1
            sage: o.automorphism_group().cardinality()
            1

        And this example is not a cyclic cover::

            sage: o.is_isomorphic(origamis.CyclicCover([1,1,1,5]))
            False
        """
        return Origami("(1,2,3,4,5,6)(7,8,9,10,11,12)(13,14)(15,16)",
                       "(1,8,5,15,13,12)(2,16,14,9,6,7)(3,10)(4,11)")

    @staticmethod
    def RegularOrigami(*args):
        r"""
        Return the regular origami of a finite group with two generators.

        The squares of the regular origami of a group `G` generated by `r`
        and `u` are the elements of `G`. The square on the right of `g` is
        `g r` and the square above `g` is `g u`. The left multiplications
        are automorphisms of the origami, and they act transitively on the
        squares.

        INPUT:

        One of the following three forms, where a group or an element comes
        either from SageMath or from libgap:

        - ``G`` -- a finite group with exactly two generators, which are
          used as ``r`` and ``u`` (``G.gens()`` for a SageMath group and
          ``GeneratorsOfGroup`` for a libgap group)

        - ``r``, ``u`` -- two elements, which generate the finite group ``G``

        - ``G``, ``r``, ``u`` -- a finite group and two elements of ``G``
          that generate it

        EXAMPLES::

            sage: from surface_dynamics import *

        A group from SageMath, with its two generators::

            sage: G = SL(2, 5)
            sage: o = origamis.RegularOrigami(G)
            sage: o.nb_squares()
            120
            sage: o.stratum_component()
            H_55(9^12)^c
            sage: o.is_regular()
            True
            sage: o.automorphism_group().cardinality()
            120

        The Eierlegende Wollmilchsau is the regular origami of the quaternion
        group::

            sage: o = origamis.RegularOrigami(QuaternionGroup())
            sage: o.is_isomorphic(origamis.EierlegendeWollmilchsau())
            True

        The origami depends on the pair of generators. The singularities
        have angle `2 \pi k` where `k` is the order of the commutator of
        ``r`` and ``u``::

            sage: G = AlternatingGroup(5)
            sage: r = G("(3,4,5)")
            sage: origamis.RegularOrigami(G, r, G("(1,2,3)")).stratum_component()
            H_21(2^20)^odd
            sage: origamis.RegularOrigami(G, r, G("(1,3)(2,4)")).stratum_component()
            H_25(4^12)^odd

        The group can be omitted, in which case it is the group generated by
        the two elements::

            sage: origamis.RegularOrigami(r, G('(1,3)(2,4)')).stratum_component()
            H_25(4^12)^odd

        A group from libgap. Its four generators are not a pair, so that two
        generators are provided::

            sage: G = libgap.SmallGroup(24, 13)
            sage: G.StructureDescription()
            "C2 x A4"
            sage: f1, f2, f3, f4 = libgap.GeneratorsOfGroup(G)
            sage: o = origamis.RegularOrigami(G, f3, f1 * f2)
            sage: o.nb_squares()
            24
            sage: o.stratum()
            H_7(1^12)

        The Heisenberg origami is the regular origami of the Heisenberg
        group::

            sage: G = libgap.SmallGroup(27, 3)
            sage: r, u = G.MinimalGeneratingSet()
            sage: o = origamis.RegularOrigami(G, r, u)
            sage: o.is_isomorphic(origamis.Heisenberg(3))
            True

        TESTS::

            sage: origamis.RegularOrigami()
            Traceback (most recent call last):
            ...
            TypeError: RegularOrigami takes 1, 2 or 3 arguments (0 given)
            sage: origamis.RegularOrigami(AbelianGroup([2, 2, 2]))
            Traceback (most recent call last):
            ...
            ValueError: the group has 3 generators; provide two generators r and u
            sage: origamis.RegularOrigami(CyclicPermutationGroup(6))
            Traceback (most recent call last):
            ...
            ValueError: the group has 1 generators; provide two generators r and u
            sage: G = libgap.SmallGroup(24, 13)
            sage: f1, f2, f3, f4 = libgap.GeneratorsOfGroup(G)
            sage: origamis.RegularOrigami(G, f1, f2)
            Traceback (most recent call last):
            ...
            ValueError: r and u do not generate the group
            sage: S = SymmetricGroup(4)
            sage: origamis.RegularOrigami(SymmetricGroup(3), S((1,2,3,4)), S((1,2)))
            Traceback (most recent call last):
            ...
            ValueError: r and u must be elements of the group
            sage: origamis.RegularOrigami(SL(2, ZZ))
            Traceback (most recent call last):
            ...
            ValueError: the group must be finite
        """
        from sage.groups.group import Group
        from sage.libs.gap.libgap import libgap

        # The squares are numbered by the position of the elements in the
        # sorted list of GAP, where a position is found by bisection:
        # SageMath only serves to read the input.
        if len(args) == 1:
            G = args[0]
            if isinstance(G, Group):
                gens = G.gens()
            else:
                gens = libgap.GeneratorsOfGroup(G)
            if len(gens) != 2:
                raise ValueError("the group has {} generators; provide two generators r and u".format(len(gens)))
            G = libgap(G)
            r, u = map(libgap, gens)
        elif len(args) == 2:
            r, u = map(libgap, args)
            G = libgap.Group([r, u])
        elif len(args) == 3:
            G, r, u = map(libgap, args)
            if r not in G or u not in G:
                raise ValueError("r and u must be elements of the group")
        else:
            raise TypeError("RegularOrigami takes 1, 2 or 3 arguments ({} given)".format(len(args)))

        if not G.IsFinite():
            raise ValueError("the group must be finite")
        if len(args) == 3 and libgap.Group([r, u]).Size() != G.Size():
            raise ValueError("r and u do not generate the group")

        elements = libgap.Elements(G)
        r_tuple = [int(libgap.Position(elements, x * r)) - 1 for x in elements]
        u_tuple = [int(libgap.Position(elements, x * u)) - 1 for x in elements]
        return Origami(r_tuple, u_tuple, as_tuple=True)


origamis = OrigamiGenerators()
