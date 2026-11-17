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
from libc.string cimport memcpy
from libc.stdint cimport uint64_t
from cysignals.signals cimport sig_on, sig_off
import warnings
from math import isnan, isinf
from operator import index

cdef extern from "lyapunov_random.h":
    ctypedef struct lyapunov_rng:
        pass

    void lyapunov_rng_seed(lyapunov_rng *r, uint64_t seed, uint64_t experiment)
    uint64_t lyapunov_rng_next(lyapunov_rng *r)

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
    void seed_quad_cover(quad_cover * qcc, uint64_t seed, uint64_t experiment)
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


def _report_failed_experiments(nb_failed, nb_experiments):
    r"""
    Report the experiments that gave a NaN or an infinity.

    The experiments with such a value are left out of the averages. A
    ``RuntimeWarning`` gives their number, and a ``RuntimeError`` is raised
    when every experiment failed.

    INPUT:

    - ``nb_failed`` -- the number of failed experiments

    - ``nb_experiments`` -- the number of experiments

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _report_failed_experiments
        sage: _report_failed_experiments(0, 3)
        sage: _report_failed_experiments(1, 3)
        doctest:warning
        ...
        RuntimeWarning: 1 of 3 experiments gave a non-finite value and are left out of the averages
        sage: _report_failed_experiments(3, 3)
        Traceback (most recent call last):
        ...
        RuntimeError: all 3 experiments gave a non-finite value
    """
    if nb_failed == 0:
        return
    if nb_failed == nb_experiments:
        raise RuntimeError("all {} experiments gave a non-finite value".format(nb_experiments))
    warnings.warn("{} of {} experiments gave a non-finite value and are left out of the averages".format(
        nb_failed, nb_experiments), RuntimeWarning, stacklevel=2)


def _seed_to_uint64(seed):
    r"""
    Return the seed as an integer between 0 and `2^{64} - 1`.

    INPUT:

    - ``seed`` -- an integer between 0 and `2^{64} - 1`, or ``None`` to draw
      64 bits from the random state of Sage

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _seed_to_uint64
        sage: _seed_to_uint64(7)
        7
        sage: set_random_seed(42)
        sage: _seed_to_uint64(None)
        2448773346235960115

    TESTS::

        sage: _seed_to_uint64(2**64)
        Traceback (most recent call last):
        ...
        ValueError: seed (=18446744073709551616) must be an integer between 0 and 2^64 - 1
        sage: _seed_to_uint64(-1)
        Traceback (most recent call last):
        ...
        ValueError: seed (=-1) must be an integer between 0 and 2^64 - 1
        sage: _seed_to_uint64('a')
        Traceback (most recent call last):
        ...
        ValueError: seed (=a) must be an integer between 0 and 2^64 - 1
    """
    if seed is None:
        from sage.misc.randstate import current_randstate
        return int(current_randstate().python_random().getrandbits(64))
    try:
        s = index(seed)
    except TypeError:
        s = -1
    if not 0 <= s < (1 << 64):
        raise ValueError("seed (={}) must be an integer between 0 and 2^64 - 1".format(seed))
    return s


def _random_stream(seed, experiment, n):
    r"""
    Return the first ``n`` outputs of the stream of an experiment.

    INPUT:

    - ``seed`` -- an integer between 0 and `2^{64} - 1`

    - ``experiment`` -- an integer between 0 and `2^{64} - 1`

    - ``n`` -- the number of outputs

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _random_stream
        sage: _random_stream(42, 0, 3)
        [12343323003495711280, 1641377365623878930, 16068605123119461831]
        sage: _random_stream(42, 1, 3)
        [1919976535055668815, 17546413030786267619, 15747774949844035586]
        sage: _random_stream(0, 0, 3)
        [9579327875526494010, 14425024493257680155, 12536166511277982743]
        sage: _random_stream(2**64 - 1, 3, 3)
        [16592266105517255574, 13341758161006036362, 18430938332127171179]
    """
    cdef lyapunov_rng r
    cdef uint64_t seed_c = seed
    cdef uint64_t experiment_c = experiment
    cdef Py_ssize_t i
    lyapunov_rng_seed(&r, seed_c, experiment_c)
    return [lyapunov_rng_next(&r) for i in range(n)]


def lyapunov_exponents_H_plus_cover(
        gp, k, twin, sigma,
        nb_experiments, nb_iterations,
        dimensions,
        np.ndarray[np.float64_t, ndim=3] projections,
        seed=None, first_experiment=0):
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

    - ``seed`` -- an integer between 0 and `2^{64} - 1`, or ``None``
      (default) to draw one from the random state of Sage; the same seed
      gives the same output

    - ``first_experiment`` -- a non-negative integer (default: 0); the
      experiment number `i` runs on the random stream of index
      ``first_experiment + i``, which must be less than `2^{64}`

    OUTPUT: a list of ``sum(dimensions) + 1`` lists, each with one value per
    experiment without a non-finite value: the speed of the geodesic first,
    then the exponents. An experiment with a NaN or an infinity is not run
    again and is left out; a ``RuntimeWarning`` gives their number, and a
    ``RuntimeError`` is raised when every experiment has one. Each
    experiment starts from the given permutation with random lengths and
    random vectors drawn from its own stream, so that its values depend on
    ``seed`` and on its index only.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import lyapunov_exponents_H_plus_cover
        sage: gp = [0, 1, 2, 3, 3, 2, 1, 0]
        sage: twin = [7, 6, 5, 4, 3, 2, 1, 0]
        sage: res = lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [2], None)
        sage: len(res)
        3
        sage: [len(r) for r in res]
        [2, 2, 2]

    The same seed gives the same output::

        sage: a = lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1)
        sage: b = lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1)
        sage: a == b
        True

    TESTS::

        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=-1)
        Traceback (most recent call last):
        ...
        ValueError: seed (=-1) must be an integer between 0 and 2^64 - 1
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1, first_experiment=-1)
        Traceback (most recent call last):
        ...
        ValueError: first_experiment (=-1) must be a non-negative integer with first_experiment + nb_experiments <= 2^64
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1, first_experiment=2**64 - 1)
        Traceback (most recent call last):
        ...
        ValueError: first_experiment (=18446744073709551615) must be a non-negative integer with first_experiment + nb_experiments <= 2^64

        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [5], None)
        Traceback (most recent call last):
        ...
        ValueError: the number of vectors (=5) must be between 1 and the dimension n * degree = 4
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [0], None)
        Traceback (most recent call last):
        ...
        ValueError: the number of vectors (=0) must be between 1 and the dimension n * degree = 4
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [], None)
        Traceback (most recent call last):
        ...
        ValueError: dimensions (=[]) must be a non-empty list of non-negative integers
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [-1, 2], None)
        Traceback (most recent call last):
        ...
        ValueError: dimensions (=[-1, 2]) must be a non-empty list of non-negative integers
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 0, 2**14, [2], None)
        Traceback (most recent call last):
        ...
        ValueError: the number of experiments (=0) must be positive
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2.5, 2**14, [2], None)
        Traceback (most recent call last):
        ...
        TypeError: ...
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 0, [2], None)
        Traceback (most recent call last):
        ...
        ValueError: the number of iterations (=0) must be positive
        sage: lyapunov_exponents_H_plus_cover(gp, 8, twin, None, 2, 2**14, [2], None)
        Traceback (most recent call last):
        ...
        ValueError: k (=8) must be between 1 and 2 * n - 1 = 7
        sage: import numpy as np
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [2], np.zeros((1, 3, 3)))
        Traceback (most recent call last):
        ...
        ValueError: projections of shape (1, 3, 3) instead of (1, 4, 4)

    The computation can be interrupted, and the next one works::

        sage: from cysignals.alarm import alarm
        sage: alarm(0.5); lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 1, 2**34, [2], None)
        Traceback (most recent call last):
        ...
        AlarmInterrupt
        sage: len(lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 1, 2**10, [2], None))
        3
    """
    cdef int i, n
    cdef int *p = NULL   # permutation
    cdef int *t = NULL   # twin
    cdef size_t **s = NULL   # sigma
    cdef size_t *s_data = NULL
    cdef size_t *s_init = NULL
    cdef uint64_t seed_c, first_c
    cdef int mode
    cdef Py_ssize_t e
    cdef size_t nc
    cdef size_t degree, j, nn, nb_vectors, size
    cdef size_t *dim = NULL
    cdef generalized_permutation *gp_c = NULL
    cdef quad_cover *qcc = NULL
    cdef double *theta = NULL
    cdef double *proj = NULL
    cdef size_t nb_iterations_c
    cdef int code
    cdef Py_ssize_t nb_failed = 0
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

    nb_experiments = index(nb_experiments)
    if nb_experiments <= 0:
        raise ValueError("the number of experiments (={}) must be positive".format(nb_experiments))
    if nb_iterations <= 0:
        raise ValueError("the number of iterations (={}) must be positive".format(nb_iterations))
    nb_iterations_c = nb_iterations

    try:
        first_py = index(first_experiment)
    except TypeError:
        first_py = -1
    if first_py < 0 or first_py + nb_experiments > (1 << 64):
        raise ValueError("first_experiment (={}) must be a non-negative integer with "
                         "first_experiment + nb_experiments <= 2^64".format(first_experiment))
    first_c = first_py
    seed_c = _seed_to_uint64(seed)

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
        s_init = <size_t *> malloc(degree * n * sizeof(size_t))
        if s == NULL or s_data == NULL or s_init == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")
        for i in range(n):
            s[i] = s_data + i * degree
        for i in range(n):
            for j in range(degree):
                s_init[i * degree + j] = sigma[i][j]

        theta = <double *> malloc(nn * sizeof(double))
        if theta == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")

        gp_c = new_generalized_permutation(p, t, k, n)
        if gp_c == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")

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
            mode = 1
        elif nb_vectors == 1:
            mode = 0
        else:
            mode = 2

        res = [[] for _ in range(nn)]

        for e in range(nb_experiments):
            # the induction permutes the intervals and the entries of sigma:
            # each experiment starts from a fresh structure, so that it
            # depends on its stream only
            memcpy(s_data, s_init, degree * n * sizeof(size_t))
            qcc = <quad_cover *> new_quad_cover(gp_c, s, degree, nb_vectors)
            if qcc == NULL:
                raise MemoryError("allocation failure in the computation of Lyapunov exponents")
            seed_quad_cover(qcc, seed_c, first_c + e)

            # the C calls between sig_on() and sig_off() allocate nothing: on
            # an interrupt, sig_on() jumps out of them and the finally clause
            # below releases every buffer
            sig_on()
            if mode == 0:
                code = top_lyapunov_exponents_H_plus(qcc, theta, nb_iterations_c)
            elif mode == 1:
                code = lyapunov_exponents_isotypic(qcc, theta, nb_iterations_c, nc, dim, proj)
            else:
                code = lyapunov_exponents_H_plus(qcc, theta, nb_iterations_c)
            sig_off()
            free_quad_cover(&qcc)
            check_code(code)
            if any(isnan(theta[j]) or isinf(theta[j]) for j in range(nn)):
                nb_failed += 1
            else:
                for j in range(nn):
                    res[j].append(theta[j])
    finally:
        free(proj)
        free(dim)
        free_quad_cover(&qcc)
        free(s_init)
        free_generalized_permutation(&gp_c)
        free(s_data)
        free(s)
        free(theta)
        free(t)
        free(p)

    _report_failed_experiments(nb_failed, nb_experiments)
    return res
