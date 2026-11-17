r"""
Python bindings for various computation of Lyapunov exponents.
"""
# ***************************************************************************
#       Copyright (C) 2019 Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ***************************************************************************

cimport numpy as np

from builtins import range

from libc.stdlib cimport malloc, free
from cysignals.signals cimport sig_on, sig_off
from math import isnan, isinf
from operator import index

cdef extern from "lyapunov_exponents.h":
    ctypedef struct quad_cover:
        pass
    ctypedef struct generalized_permutation:
        pass

    # return codes
    enum:
        LYAPUNOV_SUCCESS
        LYAPUNOV_ERROR_ALLOCATION
        LYAPUNOV_ERROR_ARGUMENT
        LYAPUNOV_ERROR_RENORMALIZATION
        LYAPUNOV_ERROR_ORTHOGONALITY

    # initialisation/allocation/free
    generalized_permutation * new_generalized_permutation(int *perm, int *twin, int k, int n)
    quad_cover * new_quad_cover(generalized_permutation * gp, size_t ** sigma, size_t degree, size_t nb_vectors)
    void set_lengths(quad_cover * qcc, long double *lengths)
    int set_random_lengths_quad_cover(quad_cover * qcc)
    int set_random_vectors(quad_cover * qcc)
    int renormalize_length_quad_cover(quad_cover *qcc)

    # int check_generalized_permutation(generalized_permutation *p)
    # int check_quad_cover(quad_cover * qcc)

    void free_generalized_permutation(generalized_permutation ** gp)
    void free_quad_cover(quad_cover ** qcc)
    # print
    # void print_generalized_permutation(generalized_permutation * p)
    void print_quad_cover(quad_cover * qcc)
    void print_vectors(quad_cover * qcc)
    void print_permutation(size_t *perm, size_t degree)

    # algorithms
    # void rauzy_induction_H_plus_quad_cover(quad_cover *qcc)

    # int orthogonalize_GS(quad_cover * qcc, double * theta)

    int lyapunov_exponents_H_plus(quad_cover *qcc, double *theta, size_t nb_induction)
    int lyapunov_exponents_isotypic(quad_cover *qcc, double *theta, size_t nb_induction, size_t nb_char, size_t *dimensions, double *proj)
    int top_lyapunov_exponents_H_plus(quad_cover *qcc, double *theta, size_t nb_iterations)


cdef int check_code(int code) except -1:
    r"""
    Raise the exception corresponding to a nonzero return ``code`` of the C
    functions declared in ``lyapunov_exponents.h``.
    """
    if code == LYAPUNOV_SUCCESS:
        return 0
    if code == LYAPUNOV_ERROR_ALLOCATION:
        raise MemoryError("allocation failure in the computation of Lyapunov exponents")
    if code == LYAPUNOV_ERROR_ARGUMENT:
        raise ValueError("invalid number of vectors or isotypic dimensions for the dimension of the cover")
    if code == LYAPUNOV_ERROR_RENORMALIZATION:
        raise RuntimeError("the lengths of the top and of the bottom intervals cannot be renormalized")
    if code == LYAPUNOV_ERROR_ORTHOGONALITY:
        raise RuntimeError("the vectors failed the orthonormality check of the isotypic components")
    raise RuntimeError("unknown error code {} in the computation of Lyapunov exponents".format(code))


def lyapunov_exponents_H_plus_cover(
        gp, k, twin, sigma,
        nb_experiments, nb_iterations,
        dimensions,
        np.ndarray[np.float64_t, ndim=3] projections, lengths, verbose):
    r"""
    Compute the Lyapunov exponents of the H^+ part of the KZ-cocycle for covering locii.

    The arguments are checked before the computation, and an error of the C
    code raises an exception.

    INPUT:

    - ``gp`` -- a generalized permutation given as a list of integers

    - ``k`` -- the length of the top interval

    - ``twin`` -- the twin data of the gp

    - ``sigma`` -- covering data

    - ``nb_experiments`` -- number of experiments

    - ``nb_iterations`` -- the number of iterations of the Rauzy induction
      to perform

    - ``dimensions`` -- number of vectors we want for each component

    - ``projections`` -- isotypic projection matrices; with projections the
      vectors are projected whatever their number, a single vector
      included

    - ``lengths`` -- ``None`` or a list of ``n`` lengths, one per label, set
      before the experiments; each experiment starts from random lengths,
      so that they do not enter the result (with ``None``, random lengths
      are drawn instead)

    - ``verbose`` -- if ``True`` print additional information concerning the
      mean and standard deviation

    OUTPUT: a list of ``sum(dimensions) + 1`` lists, each with one value per
    experiment: the speed of the geodesic first, then the exponents

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import lyapunov_exponents_H_plus_cover
        sage: gp = [0, 1, 2, 3, 3, 2, 1, 0]
        sage: twin = [7, 6, 5, 4, 3, 2, 1, 0]
        sage: res = lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [2], None,
        ....:                                       [0.3, 0.25, 0.2, 0.25], False)
        sage: len(res)
        3
        sage: [len(r) for r in res]
        [2, 2, 2]

    TESTS::

        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [5], None, None, False)
        Traceback (most recent call last):
        ...
        ValueError: the number of vectors (=5) must be between 1 and the dimension n * degree = 4
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [0], None, None, False)
        Traceback (most recent call last):
        ...
        ValueError: the number of vectors (=0) must be between 1 and the dimension n * degree = 4
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [], None, None, False)
        Traceback (most recent call last):
        ...
        ValueError: dimensions (=[]) must be a non-empty list of non-negative integers
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [-1, 2], None, None, False)
        Traceback (most recent call last):
        ...
        ValueError: dimensions (=[-1, 2]) must be a non-empty list of non-negative integers
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 0, 2**14, [2], None, None, False)
        Traceback (most recent call last):
        ...
        ValueError: the number of experiments (=0) must be positive
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 0, [2], None, None, False)
        Traceback (most recent call last):
        ...
        ValueError: the number of iterations (=0) must be positive
        sage: lyapunov_exponents_H_plus_cover(gp, 8, twin, None, 2, 2**14, [2], None, None, False)
        Traceback (most recent call last):
        ...
        ValueError: k (=8) must be between 1 and 2 * n - 1 = 7
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [2], None, [1/2, 1/2], False)
        Traceback (most recent call last):
        ...
        ValueError: lengths (=[1/2, 1/2]) must have length n = 4
        sage: import numpy as np
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [2], np.zeros((1, 3, 3)), None, False)
        Traceback (most recent call last):
        ...
        ValueError: projections of shape (1, 3, 3) instead of (1, 4, 4)

    The computation can be interrupted, and the next one works::

        sage: from cysignals.alarm import alarm
        sage: alarm(0.5); lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 1, 2**34, [2], None, None, False)
        Traceback (most recent call last):
        ...
        AlarmInterrupt
        sage: len(lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 1, 2**10, [2], None, None, False))
        3
    """
    cdef int i, n
    cdef int *p = NULL   # permutation
    cdef int *t = NULL   # twin
    cdef size_t **s = NULL   # sigma
    cdef size_t *s_data = NULL
    cdef size_t nc
    cdef size_t degree, j, nn, nb_vectors, size
    cdef size_t *dim = NULL
    cdef generalized_permutation *gp_c = NULL
    cdef quad_cover *qcc = NULL
    cdef double *theta = NULL
    cdef double *proj = NULL
    cdef long double *lengths_c = NULL
    cdef size_t nb_iterations_c
    cdef int code
    cdef np.ndarray[np.float64_t, ndim=1] flat_projections

    if not isinstance(gp, (tuple, list)) or not isinstance(twin, (tuple, list)):
        raise ValueError("gp and twin should be lists")
    if len(gp) % 2 or len(gp) != len(twin):
        raise ValueError("gp and twin should have the same even length")
    n = len(gp) // 2
    if any(gp.count(i) != 2 for i in range(n)):
        raise ValueError("gp is not a generalized permutation")
    if set(twin) != set(range(2*n)) or \
       not all(gp[twin[i]] == gp[i] for i in range(2*n)):
        raise ValueError("invalid twin")
    if not 1 <= k <= 2 * n - 1:
        raise ValueError("k (={}) must be between 1 and 2 * n - 1 = {}".format(k, 2 * n - 1))

    if sigma is None:
        sigma = [[0]]*n
        degree = 1
    elif not isinstance(sigma, (tuple, list)):
        raise ValueError("sigma should be either a tuple or a list")
    elif len(sigma) != n:
        raise ValueError("the length of sigma (={}) should be n={}".format(len(sigma), n))
    elif not all(isinstance(l, (tuple, list)) for l in sigma):
        raise ValueError("sigma should be a list of lists")
    else:
        degree = len(sigma[0])
        sd = set(range(degree))
        if not all(len(l) == <int> degree and set(l) == sd for l in sigma):
            raise ValueError("sigma should be a list of lists of length d that are permutations of {0, 1, ..., d}")
    size = n * degree

    try:
        dims = [index(d) for d in dimensions]
    except TypeError:
        dims = None
    if not dims or any(d < 0 for d in dims):
        raise ValueError("dimensions (={}) must be a non-empty list of non-negative integers".format(dimensions))
    nc = len(dims)
    nb_vectors_py = sum(dims)
    if not 1 <= nb_vectors_py <= size:
        raise ValueError("the number of vectors (={}) must be between 1 and the dimension n * degree = {}".format(nb_vectors_py, size))
    nb_vectors = nb_vectors_py

    if projections is None:
        if nc > 1:
            raise ValueError("dimensions without projections")
    elif (projections.shape[0] != <Py_ssize_t> nc or
          projections.shape[1] != <Py_ssize_t> size or
          projections.shape[2] != <Py_ssize_t> size):
        raise ValueError("projections of shape {} instead of {}".format(
            (<object> projections).shape, (nc, size, size)))

    if nb_experiments <= 0:
        raise ValueError("the number of experiments (={}) must be positive".format(nb_experiments))
    if nb_iterations <= 0:
        raise ValueError("the number of iterations (={}) must be positive".format(nb_iterations))
    nb_iterations_c = nb_iterations
    if lengths is not None and len(lengths) != n:
        raise ValueError("lengths (={}) must have length n = {}".format(lengths, n))

    nn = nb_vectors + 1
    # We add one to keep track of the length of the geodesic

    try:
        p = <int *> malloc(2*n * sizeof(int))
        t = <int *> malloc(2*n * sizeof(int))
        if p == NULL or t == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")

        for i in range(2*n):
            p[i] = gp[i]
            t[i] = twin[i]

        s = <size_t **> malloc(n * sizeof(size_t*))
        s_data = <size_t *> malloc(degree * n * sizeof(size_t))
        if s == NULL or s_data == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")
        for i in range(n):
            s[i] = s_data + i * degree
        for i in range(n):
            for j in range(degree):
                s[i][j] = sigma[i][j]

        theta = <double *> malloc(nn * sizeof(double))
        if theta == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")

        gp_c = new_generalized_permutation(p, t, k, n)
        if gp_c == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")
        # the quad_cover keeps pointers into s, which lives until the end
        qcc = <quad_cover *> new_quad_cover(gp_c, s, degree, nb_vectors)
        if qcc == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")

        if lengths is None:
            check_code(set_random_lengths_quad_cover(qcc))
        else:
            lengths_c = <long double *> malloc(n * sizeof(long double))
            if lengths_c == NULL:
                raise MemoryError("allocation failure in the computation of Lyapunov exponents")
            for i in range(n):
                lengths_c[i] = <long double> lengths[i]
            set_lengths(qcc, lengths_c)

        res = [[] for _ in range(nn)]

        # the C calls between sig_on() and sig_off() allocate nothing: on an
        # interrupt, sig_on() jumps out of them and the finally clause below
        # releases every buffer
        if nb_vectors == 1 and projections is None:
            i = 0
            while i < nb_experiments:
                sig_on()
                code = top_lyapunov_exponents_H_plus(qcc, theta, nb_iterations_c)
                sig_off()
                check_code(code)
                if not any(isnan(theta[j]) or isinf(theta[j]) for j in range(nn)):
                    for j in range(nn):
                        res[j].append(theta[j])
                    i += 1
        else:
            if projections is not None:
                dim = <size_t *> malloc(nc * sizeof(size_t))
                proj = <double *> malloc(size * size * nc * sizeof(double))
                if dim == NULL or proj == NULL:
                    raise MemoryError("allocation failure in the computation of Lyapunov exponents")
                for j in range(nc):
                    dim[j] = dims[j]

                flat_projections = projections.flatten()
                for j in range(size * size * nc):
                    proj[j] = flat_projections[j]

                i = 0
                while i < nb_experiments:
                    sig_on()
                    code = lyapunov_exponents_isotypic(qcc, theta, nb_iterations_c, nc, dim, proj)
                    sig_off()
                    check_code(code)
                    if not any(isnan(theta[j]) or isinf(theta[j]) for j in range(nn)):
                        for j in range(nn):
                            res[j].append(theta[j])
                        i += 1

            else:
                i = 0
                while i < nb_experiments:
                    sig_on()
                    code = lyapunov_exponents_H_plus(qcc, theta, nb_iterations_c)
                    sig_off()
                    check_code(code)
                    if not any(isnan(theta[j]) or isinf(theta[j]) for j in range(nn)):
                        for j in range(nn):
                            res[j].append(theta[j])
                        i += 1
    finally:
        free(lengths_c)
        free(proj)
        free(dim)
        free_quad_cover(&qcc)
        free_generalized_permutation(&gp_c)
        free(s_data)
        free(s)
        free(theta)
        free(t)
        free(p)

    return res
