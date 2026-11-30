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
from libc.stdint cimport uint64_t, SIZE_MAX
from libc.limits cimport INT_MAX
from libc.math cimport fabs, sqrt, NAN
from cysignals.signals cimport sig_on, sig_off
from cysignals.memory cimport check_malloc, sig_free
from scipy.linalg.cython_lapack cimport dgelqf, dorglq
import sys
import warnings
from math import isnan, isinf
from operator import index
from numbers import Integral

cdef extern from "lyapunov_random.h":
    ctypedef struct lyapunov_rng:
        pass

    void lyapunov_rng_seed(lyapunov_rng *r, uint64_t seed, uint64_t experiment)
    uint64_t lyapunov_rng_next(lyapunov_rng *r)

cdef extern from "lyapunov_exponents.h":
    ctypedef struct label:
        long double length
        int same_interval
        size_t *sigma
        double *v
    cdef struct Xinterval:
        int orientation
        label *lab
        Xinterval *prev
        Xinterval *next
    ctypedef Xinterval interval
    ctypedef struct quad_cover:
        size_t nb_labels
        size_t degree
        size_t nb_vectors
        interval *top
        interval *bot
        label *labels
        long double length
    ctypedef struct generalized_permutation:
        pass
    ctypedef struct zorich_block:
        interval *win
        int win_top
        int case_b
        int tie
        size_t n

    # the LAPACK routines of the orthogonalization
    ctypedef void (*lyapunov_dgelqf_t)(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info)
    ctypedef void (*lyapunov_dorglq_t)(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info)
    ctypedef struct lyapunov_lapack:
        lyapunov_dgelqf_t dgelqf
        lyapunov_dorglq_t dorglq

    int lyapunov_lapack_system(lyapunov_lapack *lapack)

    # the methods of the orthogonalization
    ctypedef enum lyapunov_orthogonalization:
        LYAPUNOV_ORTHOGONALIZATION_AUTO
        LYAPUNOV_ORTHOGONALIZATION_GRAM_SCHMIDT
        LYAPUNOV_ORTHOGONALIZATION_HOUSEHOLDER
        LYAPUNOV_ORTHOGONALIZATION_LAPACK

    # return codes
    enum:
        LYAPUNOV_SUCCESS
        LYAPUNOV_ERROR_ALLOCATION
        LYAPUNOV_ERROR_ARGUMENT
        LYAPUNOV_ERROR_RENORMALIZATION
        LYAPUNOV_ERROR_LAPACK
        LYAPUNOV_TIE

    # initialisation/allocation/free
    generalized_permutation * new_generalized_permutation(int *perm, int *twin, int k, int n)
    quad_cover * new_quad_cover(generalized_permutation * gp, size_t ** sigma, size_t degree, size_t nb_vectors, const lyapunov_lapack *lapack, lyapunov_orthogonalization orthogonalization)
    void seed_quad_cover(quad_cover * qcc, uint64_t seed, uint64_t experiment)
    int renormalize_length_quad_cover(quad_cover *qcc)

    # int check_generalized_permutation(generalized_permutation *p)
    # int check_quad_cover(quad_cover * qcc)

    void free_generalized_permutation(generalized_permutation ** gp)
    void free_quad_cover(quad_cover ** qcc)
    void set_lengths(quad_cover * qcc, long double * lengths)
    # print
    # void print_generalized_permutation(generalized_permutation * p)
    void print_quad_cover(quad_cover * qcc)
    void print_vectors(quad_cover * qcc)
    void print_permutation(size_t *perm, size_t degree)

    # algorithms
    void rauzy_induction_H_plus_quad_cover(quad_cover *qcc)
    int zorich_plan(quad_cover *qcc, zorich_block *block)
    int zorich_apply(quad_cover *qcc, zorich_block *block, size_t j)
    long double zorich_taken(const zorich_block *block, size_t j)
    int zorich_finish(quad_cover *qcc, const zorich_block *block)

    # int orthogonalize_vectors(quad_cover * qcc, double * theta)
    void householder_lq_factor(int m, int n, double *a, int lda, double *tau, double *work)
    void householder_lq_form_q(int m, int n, double *a, int lda, const double *tau, double *work)
    void gram_schmidt_rows(int m, int n, double *a, int lda, double *sqnorms, double *scal, double *scal_new)

    int lyapunov_exponents_H_plus(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double orthogonalization_time, double *theta, double *theta_half, size_t *steps)
    int lyapunov_exponents_isotypic(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double orthogonalization_time, double *theta, double *theta_half, size_t *steps, size_t nb_char, size_t *dimensions, double *proj)
    int top_lyapunov_exponents_H_plus(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double *theta, double *theta_half, size_t *steps)


cdef void _fill_lapack(lyapunov_lapack *lapack):
    r"""
    Fill ``lapack`` with the routines of the LAPACK library linked when the
    extension was built for it, and with those of SciPy otherwise.
    """
    if not lyapunov_lapack_system(lapack):
        lapack.dgelqf = <lyapunov_dgelqf_t> dgelqf
        lapack.dorglq = <lyapunov_dorglq_t> dorglq


def _lapack_provider():
    r"""
    Return where the LAPACK routines of the orthogonalization come from.

    OUTPUT: ``'scipy'`` (the default build) or ``'system'`` (a build with the
    environment variable ``SURFACE_DYNAMICS_LAPACK`` set to ``system`` or to
    the name of a pkg-config package)

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _lapack_provider
        sage: _lapack_provider() in ('scipy', 'system')
        True
    """
    cdef lyapunov_lapack probe
    probe.dgelqf = NULL
    probe.dorglq = NULL
    if lyapunov_lapack_system(&probe):
        return 'system'
    return 'scipy'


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
    if code == LYAPUNOV_ERROR_LAPACK:
        raise RuntimeError("a LAPACK routine failed in the orthogonalization of the vectors")
    if code == LYAPUNOV_TIE:
        # the runs count a tie as a failed experiment before reaching this
        # check, so it only guards a direct call
        raise RuntimeError("two equal lengths compared in a Zorich step")
    raise RuntimeError("unknown error code {} in the computation of Lyapunov exponents".format(code))


def _report_failed_experiments(nb_failed, nb_experiments, nb_capped=0):
    r"""
    Report the experiments that gave a NaN or an infinity or met a tie of two
    lengths, and those that reached ``nb_iterations`` before
    ``teichmueller_time``.

    These experiments are left out of the averages. A ``RuntimeWarning``
    gives the number of each kind, and a ``RuntimeError`` is raised when no
    experiment is left.

    INPUT:

    - ``nb_failed`` -- the number of failed experiments

    - ``nb_experiments`` -- the number of experiments

    - ``nb_capped`` -- (default: 0) the number of experiments that reached
      ``nb_iterations`` before ``teichmueller_time``

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _report_failed_experiments
        sage: _report_failed_experiments(0, 3)
        sage: _report_failed_experiments(1, 3)
        doctest:warning
        ...
        RuntimeWarning: 1 of 3 experiments failed (non-finite value or tie of two lengths) and are left out of the averages
        sage: _report_failed_experiments(3, 3)
        Traceback (most recent call last):
        ...
        RuntimeError: all 3 experiments failed (non-finite value or tie of two lengths)

    The experiments stopped by ``nb_iterations``::

        sage: _report_failed_experiments(0, 3, 1)
        doctest:warning
        ...
        RuntimeWarning: 1 of 3 experiments reached nb_iterations before teichmueller_time and are left out of the averages; raise nb_iterations
        sage: _report_failed_experiments(0, 3, 3)
        Traceback (most recent call last):
        ...
        RuntimeError: all 3 experiments are left out: 0 failed (non-finite value or tie of two lengths) and 3 reached nb_iterations before teichmueller_time; raise nb_iterations
        sage: _report_failed_experiments(1, 3, 2)
        Traceback (most recent call last):
        ...
        RuntimeError: all 3 experiments are left out: 1 failed (non-finite value or tie of two lengths) and 2 reached nb_iterations before teichmueller_time; raise nb_iterations

    TESTS::

        sage: import warnings
        sage: with warnings.catch_warnings(record=True) as w:
        ....:     warnings.simplefilter("always")
        ....:     _report_failed_experiments(1, 4, 2)
        sage: [str(x.message) for x in w]
        ['1 of 4 experiments failed (non-finite value or tie of two lengths) and are left out of the averages',
         '2 of 4 experiments reached nb_iterations before teichmueller_time and are left out of the averages; raise nb_iterations']
    """
    if nb_failed + nb_capped == nb_experiments:
        if nb_capped == 0:
            raise RuntimeError("all {} experiments failed (non-finite value or tie of two lengths)".format(nb_experiments))
        raise RuntimeError("all {} experiments are left out: {} failed (non-finite value or tie of two lengths) and {} reached "
                           "nb_iterations before teichmueller_time; raise nb_iterations".format(
                               nb_experiments, nb_failed, nb_capped))
    if nb_failed:
        warnings.warn("{} of {} experiments failed (non-finite value or tie of two lengths) and are left out of the averages".format(
            nb_failed, nb_experiments), RuntimeWarning, stacklevel=2)
    if nb_capped:
        warnings.warn("{} of {} experiments reached nb_iterations before teichmueller_time and are left out "
                      "of the averages; raise nb_iterations".format(nb_capped, nb_experiments),
                      RuntimeWarning, stacklevel=2)


def _report_bias(labels, gaps, errors, nb_kept):
    r"""
    Warn when the estimates of the exponents of the full run and of its half
    differ beyond their statistical error.

    The estimate of an exponent as a ratio of sums has a bias of order
    `1/T`, with `T` the Teichmüller time of the run, which the half run
    doubles. The gap between the two estimates is therefore an estimate of
    the bias (up to a factor), and its noise is of the order of its
    standard error. A single ``RuntimeWarning`` names all the exponents
    whose gap exceeds ``q`` times its error.

    The standard error comes from ``nb_kept`` experiments, so it is itself
    noisy for small ``nb_kept``: ``q`` is the quantile of the Student law
    with ``nb_kept - 1`` degrees of freedom that has the two-sided tail of 4
    standard deviations of the normal law. A plain factor 4 would fire at
    random for small ``nb_kept``. Nothing is reported for a single
    experiment, which has no error.

    The callers leave out an exponent whose exact value is known (the 1 of
    the output convention): a bias on it tells nothing, and its statistical
    error is small against its bias of order `1/T`, so that the test would
    flag it.

    INPUT:

    - ``labels`` -- a list of strings naming the exponents

    - ``gaps``, ``errors`` -- the gaps between the full and the half
      estimates of the exponents and their standard errors (see
      :func:`~surface_dynamics.misc.statistics.ratio_gap_and_standard_error`)

    - ``nb_kept`` -- the number of experiments that gave the estimates

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _report_bias
        sage: _report_bias(['theta_1', 'theta_2'], [0.001, -0.002], [0.01, 0.01], 10)
        sage: _report_bias(['theta_1', 'theta_2', 'theta_3'], [1.0, 0.001, -1.0], [0.01, 0.01, 0.01], 10)
        doctest:warning
        ...
        RuntimeWarning: the estimates of exponents theta_1, theta_3 differ between the full run and its half beyond their statistical error: their bias is not covered by the error; raise nb_iterations or teichmueller_time
        sage: _report_bias(['theta_1'], [1.0], [float('nan')], 1)
    """
    if nb_kept < 2:
        return
    from scipy.stats import norm, t
    q = t.isf(norm.sf(4), nb_kept - 1)
    biased = [label for label, gap, error in zip(labels, gaps, errors) if abs(gap) > q * error]
    if biased:
        warnings.warn("the estimates of exponents {} differ between the full run and its half beyond their "
                      "statistical error: their bias is not covered by the error; raise nb_iterations or "
                      "teichmueller_time".format(", ".join(biased)), RuntimeWarning, stacklevel=2)


def _zero_test(label, numerators, times, numerators_half, times_half, advice="raise nb_vectors"):
    r"""
    Test that an exponent is zero, from its raw sums at the end of the run
    and at the end of its half, and warn when it does not look like zero.

    With `S`, `S_h` the sums of the ``numerators`` and of the
    ``numerators_half`` (the logarithms of the norm of the tested vector at
    the two ends), and `U`, `U_h` the sums of the ``times`` and of the
    ``times_half`` over the `n` experiments, the logarithm of the norm grows
    like `T^\alpha` with `\alpha = \log(S / S_h) / \log(U / U_h)`, about 1
    for a positive exponent. For a zero exponent the norm grows at most like
    a power of `T`, whose logarithm gives

    .. MATH::

        \alpha_0 = \frac{\log(\log(U / n) / \log(U_h / n))}{\log(U / U_h)}

    whatever the power; it is ``nan`` when `\log(U_h / n) \leq 0`. The ratio
    of the times replaces `\log 2`, since the two ends differ from `T` and
    `T/2` by up to one Rauzy step.

    A ``RuntimeWarning`` is issued when `\alpha - \alpha_0` exceeds ``q``
    times the standard error of `\alpha`, with ``q`` the quantile of
    :func:`_report_bias`. Nothing is reported for a single experiment, nor
    when a value is not finite.

    INPUT:

    - ``label`` -- a string naming the tested exponent

    - ``numerators``, ``times``, ``numerators_half``, ``times_half`` -- the
      raw sums of the exponent and the Teichmüller times of the kept
      experiments, at the end of the run and at the end of its half

    - ``advice`` -- a string (default ``"raise nb_vectors"``) ending the
      warning, telling how to compute more exponents

    OUTPUT:

    A :class:`~surface_dynamics.misc.statistics.ZeroTest` with ``alpha``,
    its standard error (see
    :func:`~surface_dynamics.misc.statistics.growth_exponent_and_standard_error`)
    and the reference `\alpha_0`.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _zero_test
        sage: x, y = [2.0, 2.2, 1.8, 2.1], [100.0, 101.0, 99.0, 100.0]
        sage: xh, yh = [1.8, 2.0, 1.7, 1.9], [50.0, 51.0, 49.0, 50.0]
        sage: _zero_test('theta_2', x, y, xh, yh)
        ZeroTest(alpha=0.130396637255..., error=0.015254901271..., reference=0.235339618329...)

    A positive exponent::

        sage: x, y = [95.0, 105.0, 100.0, 98.0], [100.0, 101.0, 99.0, 100.0]
        sage: xh, yh = [48.0, 52.0, 51.0, 49.0], [50.0, 51.0, 49.0, 50.0]
        sage: t = _zero_test('theta_2', x, y, xh, yh)
        doctest:warning
        ...
        RuntimeWarning: the exponent theta_2 does not look like zero: between the half run and the full run the logarithm of its norm grows like T^alpha with alpha = 0.99 (standard error 0.02), against 0.24 for a zero exponent; it may be positive: raise nb_vectors
        sage: t
        ZeroTest(alpha=0.992768430768..., error=0.015056112818..., reference=0.235339618329...)

    Another advice::

        sage: t = _zero_test('theta_2', x, y, xh, yh, advice="raise k")
        doctest:warning
        ...
        RuntimeWarning: ...it may be positive: raise k

    A single experiment has no error and gives no warning::

        sage: _zero_test('theta_2', [95.0], [100.0], [48.0], [50.0])
        ZeroTest(alpha=0.984893107609..., error=nan, reference=0.235339618329...)
    """
    from math import log, isfinite
    from surface_dynamics.misc.statistics import growth_exponent_and_standard_error, ZeroTest
    alpha, error = growth_exponent_and_standard_error(numerators, times, numerators_half, times_half)
    n = len(times)
    U = float(sum(times))
    U_h = float(sum(times_half))
    reference = float('nan')
    if U_h > n and U > n and U != U_h:
        reference = log(log(U / n) / log(U_h / n)) / log(U / U_h)
    if n >= 2 and isfinite(alpha) and isfinite(error) and isfinite(reference):
        from scipy.stats import norm, t
        q = t.isf(norm.sf(4), n - 1)
        if alpha - reference > q * error:
            warnings.warn("the exponent {} does not look like zero: between the half run and the full run the "
                          "logarithm of its norm grows like T^alpha with alpha = {:.2f} (standard error {:.2f}), "
                          "against {:.2f} for a zero exponent; it may be positive: {}".format(
                              label, alpha, error, reference, advice), RuntimeWarning, stacklevel=2)
    return ZeroTest(float(alpha), float(error), float(reference))


def _teichmueller_time_to_double(teichmueller_time):
    r"""
    Return ``teichmueller_time`` as a float, and 0 for ``None``.

    INPUT:

    - ``teichmueller_time`` -- a positive finite real number, or ``None``

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _teichmueller_time_to_double
        sage: _teichmueller_time_to_double(None)
        0.0
        sage: _teichmueller_time_to_double(100)
        100.0
        sage: _teichmueller_time_to_double(1/2)
        0.5

    TESTS::

        sage: _teichmueller_time_to_double(0)
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=0) must be a positive finite real number
        sage: _teichmueller_time_to_double(-1)
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=-1) must be a positive finite real number
        sage: _teichmueller_time_to_double(float('inf'))
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=inf) must be a positive finite real number
        sage: _teichmueller_time_to_double(float('nan'))
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=nan) must be a positive finite real number
        sage: _teichmueller_time_to_double('a')
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=a) must be a positive finite real number
    """
    if teichmueller_time is None:
        return 0.0
    try:
        t = float(teichmueller_time)
    except (TypeError, ValueError):
        t = float('nan')
    if not (t > 0 and not isinf(t)):
        raise ValueError("teichmueller_time (={}) must be a positive finite real number".format(teichmueller_time))
    return t


# The default counts are deterministic functions of the input, so that a
# seed gives the same output on every machine. The default Teichmüller time
# is the budget of a call, less its fixed cost, over a model of the cost of
# a unit of Teichmüller time; the coefficients below are in seconds.
#
# the Teichmüller time per Zorich step: _TAU_LETTER / d + _TAU_SQUARE / d^2
_TAU_LETTER = 1.52
_TAU_SQUARE = 1.59
# a Zorich step: a fixed part, the permutations of the sheets (per sheet)
# and the labels of the vectors (per vector and sheet); the lengths,
# renormalized only when small, leave no part per letter
_STEP = 6.45e-08
_STEP_SHEET = 3.90e-08
_STEP_VECTOR = 2.36e-09
# a Zorich step of the one-vector path
_SINGLE_STEP = 6.39e-08
_SINGLE_STEP_SHEET = 4.20e-08
# an orthogonalization: a fixed part, the normalization (per entry of the
# vectors), the LQ of LAPACK from _LAPACK_FROM vectors (per entry and
# vector; the hand-written LQ below costs as the normalization does) and
# the dense projections (per entry of the projectors and vector)
_ORTH = 4.72e-07
_ORTH_ENTRY = 1.63e-08
_ORTH_LAPACK = 1.31e-10
_ORTH_PROJECTION = 7.69e-10
_LAPACK_FROM = 23
# the fixed cost of a call: a constant, the cover (per square of its
# dimension), the projectors (a constant and, per character, the square of
# the dimension)
_CALL = 2.87e-4
_CALL_SQUARE = 6.39e-8
_PROJECTORS = 4.23e-3
_PROJECTORS_SQUARE = 3.20e-6
_BUDGET = 3.0
# the first units of time are a transient on the large strata
_MIN_TIME = 100


def _zorich_speed(d):
    r"""
    Return the model of the Teichmüller time per Zorich step on a stratum
    with ``d`` letters, which the default ``teichmueller_time`` uses.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _zorich_speed
        sage: _zorich_speed(4)  # abs tol 1e-12
        0.479375
    """
    return _TAU_LETTER / d + _TAU_SQUARE / d**2


def _cost_per_time(d, N, k, nb_chars, orthogonalization_time):
    r"""
    Return the model of the cost, in seconds, of one unit of Teichmüller
    time of one experiment.

    The cost of the Zorich steps is divided by the Teichmüller time of a
    step, and that of an orthogonalization by the time between two, the
    first Zorich step past ``orthogonalization_time`` being half a step
    later on average. A single vector without projections is never
    orthogonalized.

    INPUT:

    - ``d`` -- the number of letters

    - ``N`` -- the degree of the cover

    - ``k`` -- the number of vectors

    - ``nb_chars`` -- the number of characters with projections, ``0``
      without

    - ``orthogonalization_time`` -- the interval between two
      orthogonalizations

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _cost_per_time
        sage: _cost_per_time(4, 1, 1, 0, 16)  # abs tol 1e-11
        2.2091e-07
        sage: _cost_per_time(4, 1, 2, 0, 16)  # abs tol 1e-11
        2.6285e-07
    """
    tau = _zorich_speed(d)
    if k == 1 and not nb_chars:
        return _SINGLE_STEP * (1 / tau) + _SINGLE_STEP_SHEET * (N / tau)
    n = N * d
    rate = 1 / (orthogonalization_time + tau / 2)
    # floating-point addition is not associative: a fixed order of the
    # terms keeps the default time, rounded from this cost, reproducible
    c = _STEP * (1 / tau) + _STEP_SHEET * (N / tau) + _STEP_VECTOR * (k * N / tau)
    c = c + _ORTH * (1 * rate) + _ORTH_ENTRY * (n * k * rate)
    if k >= _LAPACK_FROM:
        c = c + _ORTH_LAPACK * (n * k * k * rate)
    if nb_chars:
        c = c + _ORTH_PROJECTION * (n * n * k * rate)
    return c


def _fixed_cost(d, N, nb_chars):
    r"""
    Return the model of the fixed cost, in seconds, of a call: a constant,
    the cover, and the projectors of the characters when ``nb_chars`` is
    positive.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _fixed_cost
        sage: _fixed_cost(4, 1, 0)  # abs tol 1e-12
        0.0002880224
        sage: _fixed_cost(3, 7, 4)  # abs tol 1e-12
        0.0101899799
    """
    n = N * d
    f = _CALL * 1 + _CALL_SQUARE * (n * n)
    if nb_chars:
        f = f + _PROJECTORS + _PROJECTORS_SQUARE * (n * n * nb_chars)
    return f


def _round2(x):
    r"""
    Return the positive real number ``x`` rounded to two significant digits.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _round2
        sage: _round2(1234567.8), _round2(856.2), _round2(0.01234)
        (1200000, 860, 0.012)
    """
    from math import floor, log10
    x = float(x)
    e = floor(log10(x)) - 1
    v = round(x / 10**e) * 10**e
    return int(v) if v >= 10 else float('%.2g' % v)


def _default_orthogonalization_time(d, N, k, p, nb_chars):
    r"""
    Return the default ``orthogonalization_time``.

    Over an interval `dT` the vectors separate by a factor `\exp(\mathrm{gap}\,
    dT)`, `\mathrm{gap}` the difference between the first and the last
    exponent they carry, and the LQ factorization breaks down as
    `\mathrm{gap}\, dT` approaches `\log(1/\epsilon)`, about 36. The interval
    is 16 when the vectors carry the non-negative exponents only (``k <= p``),
    where the gap is at most 1, and 4 beyond, where the negative exponents
    bring it up to 2 and lose their accuracy sooner.

    It is 4 too on a cover without projections: such a run may carry two
    close exponents, an exponent of the base pulled back beside one of the
    cover, whose split follows any perturbation; a long interval gives it a
    signed bias, which the dispersion between the experiments does not
    show. The input does not tell such a pair, hence the short interval on
    every cover without projections.

    The vectors may come in blocks, each projected and orthogonalized on its
    own (the parts of an involution): ``k`` and ``p`` are then given per
    block, and the interval is 4 as soon as one block carries more vectors
    than its non-negative exponents, since the gap carried by a block
    decides the accuracy of its LQ factorization, whatever the other blocks
    carry.

    INPUT:

    - ``d`` -- the number of letters

    - ``N`` -- the degree of the cover

    - ``k`` -- the number of vectors of the run, a tested one included, or
      a list or a tuple of the numbers of vectors of its blocks

    - ``p`` -- the number of non-negative exponents (the genus, or the sum
      of the dimensions of the characters), a list or a tuple of those of
      the blocks when ``k`` is one, of the same length, or ``None`` when it
      is not known, which counts as ``k > p``

    - ``nb_chars`` -- the number of characters with projections, ``0``
      without

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _default_orthogonalization_time
        sage: _default_orthogonalization_time(4, 1, 2, 2, 0)
        16
        sage: _default_orthogonalization_time(4, 1, 3, 2, 0)
        4
        sage: _default_orthogonalization_time(4, 5, 8, 8, 0)
        4
        sage: _default_orthogonalization_time(3, 7, 6, 6, 3)
        16
        sage: _default_orthogonalization_time(4, 1, 2, None, 0)
        4

    Per block, one block beyond its bound is enough for the short interval,
    even if the total stays within the total bound::

        sage: _default_orthogonalization_time(2, 10, [3, 2], [3, 2], 2)
        16
        sage: _default_orthogonalization_time(2, 10, [4, 0], [3, 2], 2)
        4
        sage: _default_orthogonalization_time(2, 10, [0, 3], [3, 2], 2)
        4
        sage: _default_orthogonalization_time(2, 10, [2, 1], [3, 2], 2)
        16
        sage: _default_orthogonalization_time(2, 10, [2, 1], None, 2)
        4

    TESTS::

        sage: _default_orthogonalization_time(2, 10, [2, 1], [3], 2)
        Traceback (most recent call last):
        ...
        ValueError: k (=[2, 1]) and p (=[3]) must be two integers or two sequences of the same length
        sage: _default_orthogonalization_time(2, 10, [2, 1], 5, 2)
        Traceback (most recent call last):
        ...
        ValueError: k (=[2, 1]) and p (=5) must be two integers or two sequences of the same length
    """
    if p is None or _beyond_bound(k, p) or (N > 1 and nb_chars == 0):
        return 4
    return 16


def _beyond_bound(k, p):
    r"""
    Return whether the vectors ``k`` exceed the non-negative exponents
    ``p``, in some block when both are given per block.

    INPUT:

    - ``k``, ``p`` -- two integers, or two lists or tuples of integers of
      the same length, as in :func:`_default_orthogonalization_time`

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _beyond_bound
        sage: _beyond_bound(5, 5), _beyond_bound(6, 5)
        (False, True)
        sage: _beyond_bound([4, 0], [3, 2]), _beyond_bound((3, 2), (3, 2))
        (True, False)

    TESTS::

        sage: _beyond_bound(4, [3, 2])
        Traceback (most recent call last):
        ...
        ValueError: k (=4) and p (=[3, 2]) must be two integers or two sequences of the same length
    """
    blocks_k = isinstance(k, (list, tuple))
    blocks_p = isinstance(p, (list, tuple))
    if blocks_k != blocks_p or (blocks_k and len(k) != len(p)):
        raise ValueError("k (={}) and p (={}) must be two integers or two sequences of the same "
                         "length".format(k, p))
    if blocks_k:
        return any(ki > pi for ki, pi in zip(k, p))
    return k > p


def _default_teichmueller_time(d, N, k, p, nb_chars, nb_experiments):
    r"""
    Return the default ``teichmueller_time``.

    It is a deterministic function of the input, the same on every machine
    so that a seed gives the same output everywhere: the budget of a call
    less its fixed cost (see :func:`_fixed_cost`), over the cost of the
    ``nb_experiments`` experiments per unit of Teichmüller time at the
    default interval (see :func:`_cost_per_time` and
    :func:`_default_orthogonalization_time`), with two significant digits
    and at least 100, the first units of time being a transient on the large
    strata. With ``k`` given per block, the cost is that of all the vectors,
    the interval that of the blocks.

    INPUT: those of :func:`_default_orthogonalization_time`, and
    ``nb_experiments``

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _default_teichmueller_time
        sage: _default_teichmueller_time(4, 1, 2, 2, 0, 10)
        1100000
        sage: _default_teichmueller_time(397, 1, 100, 100, 0, 10)
        1900
        sage: _default_teichmueller_time(397, 1, 100, 100, 0, 10**6)
        100

    Per block, the same time as the total when the interval is the same, a
    shorter one when a block takes the short interval, which orthogonalizes
    more often::

        sage: _default_teichmueller_time(2, 10, [3, 2], [3, 2], 2, 4)
        1000000
        sage: _default_teichmueller_time(2, 10, 5, 5, 2, 4)
        1000000
        sage: _default_teichmueller_time(2, 10, [4, 0], [3, 2], 2, 4) < _default_teichmueller_time(2, 10, 4, 5, 2, 4)
        True
    """
    dT = _default_orthogonalization_time(d, N, k, p, nb_chars)
    if isinstance(k, (list, tuple)):
        k = sum(k)
    c = _cost_per_time(d, N, k, nb_chars, dT)
    T = (_BUDGET - _fixed_cost(d, N, nb_chars)) / (nb_experiments * c)
    return max(_MIN_TIME, _round2(T)) if T > 0 else _MIN_TIME


def _warn_nb_iterations_alone(nb_iterations, teichmueller_time):
    r"""
    Warn that ``nb_iterations`` without ``teichmueller_time`` is deprecated.

    The public methods call it once, and pass the counts on to private
    methods that do not warn. The warning names the first frame outside
    ``surface_dynamics``, the line of the user: a call through a stratum,
    which goes through a labelled method, is then shown under the default
    filters, which ignore a ``DeprecationWarning`` attributed to a library
    module.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _warn_nb_iterations_alone
        sage: _warn_nb_iterations_alone(None, None)
        sage: _warn_nb_iterations_alone(2**10, 100)
        sage: _warn_nb_iterations_alone(2**10, None)
        doctest:warning
        ...
        DeprecationWarning: nb_iterations without teichmueller_time is deprecated: nb_iterations counts Zorich steps, whose Teichmüller time depends on the stratum; give teichmueller_time, of which nb_iterations is then a cap on the Zorich steps
    """
    if nb_iterations is not None and teichmueller_time is None:
        warnings.warn("nb_iterations without teichmueller_time is deprecated: nb_iterations counts Zorich steps, "
                      "whose Teichmüller time depends on the stratum; give teichmueller_time, of which "
                      "nb_iterations is then a cap on the Zorich steps", DeprecationWarning,
                      stacklevel=_user_stacklevel())


def _user_stacklevel():
    r"""
    Return the ``stacklevel`` of :func:`warnings.warn`, called from this
    module, that names the first frame outside ``surface_dynamics``.

    A Cython function has no frame: level 1 is the innermost Python frame,
    the caller of the function of this module that warns.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _user_stacklevel
        sage: _user_stacklevel()
        1
    """
    frame = sys._getframe(0)
    level = 1
    while frame is not None and frame.f_globals.get('__name__', '').startswith('surface_dynamics.'):
        frame = frame.f_back
        level += 1
    return level


def _resolve_counts(nb_iterations, teichmueller_time, orthogonalization_time,
                    d, N, k, p, nb_chars, nb_experiments):
    r"""
    Return the triple ``(nb_iterations, teichmueller_time,
    orthogonalization_time)`` of a run, the defaults filled in.

    Both counts ``None`` give the default time without cap; a time alone, no
    cap; ``nb_iterations`` alone, a run of that many Zorich steps without a
    time (deprecated, see :func:`_warn_nb_iterations_alone`, which the caller
    has called). An interval ``None`` gives the default interval.

    INPUT: the counts of a method, then those of
    :func:`_default_teichmueller_time`, ``k`` and ``p`` possibly given per
    block of vectors orthogonalized on its own

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _resolve_counts
        sage: _resolve_counts(None, None, None, 4, 1, 2, 2, 0, 10)
        (None, 1100000, 16)
        sage: _resolve_counts(2**10, None, None, 4, 1, 2, 2, 0, 10)
        (1024, None, 16)
        sage: _resolve_counts(2**10, 100, 1, 4, 1, 3, 2, 0, 10)
        (1024, 100, 1)

    Per block::

        sage: _resolve_counts(None, None, None, 2, 10, [3, 2], [3, 2], 2, 4)
        (None, 1000000, 16)
        sage: _resolve_counts(2**10, 100, None, 2, 10, [0, 3], [3, 2], 2, 4)
        (1024, 100, 4)
    """
    if nb_iterations is None and teichmueller_time is None:
        teichmueller_time = _default_teichmueller_time(d, N, k, p, nb_chars, nb_experiments)
    if orthogonalization_time is None:
        orthogonalization_time = _default_orthogonalization_time(d, N, k, p, nb_chars)
    return nb_iterations, teichmueller_time, orthogonalization_time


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


def _lq_factorization(rows, algorithm='householder', lda=None):
    r"""
    Return the diagonal of `L` and the rows of `Q` of the LQ factorization
    of a block of rows, as in the orthogonalization of the vectors.

    The block is stored column-major with leading dimension ``lda``, as a
    block of vectors inside all the vectors; the rows beyond the block are
    filled with NaN and must be left untouched.

    INPUT:

    - ``rows`` -- a list of `m` lists of `n` floats, `1 \leq m \leq n`

    - ``algorithm`` -- (default: ``'householder'``) ``'householder'`` for the
      factorization written in C, ``'lapack'`` for ``dgelqf`` then
      ``dorglq`` of LAPACK, ``'gram-schmidt'`` for the classical
      Gram-Schmidt process written in C, whose `|L_{jj}|` is the norm of
      row `j` once projected on the orthogonal of the previous rows

    - ``lda`` -- (default: `m`) the leading dimension, at least `m`

    OUTPUT:

    A pair ``(diagonal, q)``: the list of the `|L_{jj}|`, read between the
    factorization and the formation of `Q`, and the list of the `m`
    orthonormal rows of `Q`.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _lq_factorization
        sage: diagonal, q = _lq_factorization([[3, 4, 0], [1, 1, 1]])
        sage: diagonal
        [5.0, 1.019803902718557]
        sage: [[round(x, 12) + 0.0 for x in row] for row in q]
        [[-0.6, -0.8, 0.0], [0.156892908111, -0.117669681083, 0.980580675691]]

    The same factorization by LAPACK, the block stored with a leading
    dimension above its number of rows::

        sage: diagonal, q = _lq_factorization([[3, 4, 0], [1, 1, 1]], algorithm='lapack', lda=4)
        sage: diagonal
        [5.0, 1.019803902718557]
        sage: [[round(x, 12) + 0.0 for x in row] for row in q]
        [[-0.6, -0.8, 0.0], [0.156892908111, -0.117669681083, 0.980580675691]]

    The Gram-Schmidt process gives the same diagonal and, up to signs, the
    same rows::

        sage: diagonal, q = _lq_factorization([[3, 4, 0], [1, 1, 1]], algorithm='gram-schmidt', lda=4)
        sage: diagonal
        [5.0, 1.019803902718557]
        sage: [[round(x, 12) + 0.0 for x in row] for row in q]
        [[0.6, 0.8, 0.0], [0.156892908111, -0.117669681083, 0.980580675691]]

    The block must not have more rows than columns::

        sage: _lq_factorization([[1, 2], [3, 4], [5, 6]])
        Traceback (most recent call last):
        ...
        ValueError: the block must have 1 <= m <= n, got m = 3 rows of n = 2 entries

    TESTS::

        sage: _lq_factorization([])
        Traceback (most recent call last):
        ...
        ValueError: the block must have 1 <= m <= n, got m = 0 rows of n = 0 entries
        sage: _lq_factorization([[1, 2], [3]])
        Traceback (most recent call last):
        ...
        ValueError: the rows must have the same length
        sage: _lq_factorization([[1, 2]], lda=0)
        Traceback (most recent call last):
        ...
        ValueError: lda (=0) must be at least the number of rows 1
        sage: _lq_factorization([[1, 2]], algorithm='qr')
        Traceback (most recent call last):
        ...
        ValueError: algorithm (='qr') must be 'householder', 'lapack' or 'gram-schmidt'
    """
    cdef double *a = NULL
    cdef double *tau = NULL
    cdef double *work = NULL
    cdef double *scal = NULL
    cdef double *scal_new = NULL
    cdef double optimum[2]
    cdef int mm, nn, ldaa, lwork, info = 0
    cdef Py_ssize_t i, c
    cdef lyapunov_lapack lapack

    rows = [[float(x) for x in row] for row in rows]
    m = len(rows)
    n = len(rows[0]) if rows else 0
    if any(len(row) != n for row in rows):
        raise ValueError("the rows must have the same length")
    if not 1 <= m <= n:
        raise ValueError("the block must have 1 <= m <= n, got m = {} rows of n = {} entries".format(m, n))
    if lda is None:
        lda = m
    lda = index(lda)
    if lda < m:
        raise ValueError("lda (={}) must be at least the number of rows {}".format(lda, m))
    if algorithm not in ('householder', 'lapack', 'gram-schmidt'):
        raise ValueError("algorithm (={!r}) must be 'householder', 'lapack' or 'gram-schmidt'".format(algorithm))
    if lda * n > INT_MAX:
        raise ValueError("the block is too large")
    mm = m
    nn = n
    ldaa = lda

    try:
        a = <double *> check_malloc(ldaa * nn * sizeof(double))
        tau = <double *> check_malloc(mm * sizeof(double))
        for c in range(nn):
            for i in range(mm):
                a[i + ldaa * c] = rows[i][c]
            for i in range(mm, ldaa):
                a[i + ldaa * c] = NAN

        if algorithm == 'householder':
            work = <double *> check_malloc(mm * sizeof(double))
            householder_lq_factor(mm, nn, a, ldaa, tau, work)
            diagonal = [fabs(a[i + ldaa * i]) for i in range(mm)]
            householder_lq_form_q(mm, nn, a, ldaa, tau, work)
        elif algorithm == 'gram-schmidt':
            work = <double *> check_malloc(mm * sizeof(double))
            scal = <double *> check_malloc(mm * sizeof(double))
            scal_new = <double *> check_malloc(mm * sizeof(double))
            gram_schmidt_rows(mm, nn, a, ldaa, work, scal, scal_new)
            diagonal = [sqrt(work[i]) for i in range(mm)]
        else:
            _fill_lapack(&lapack)
            lwork = -1
            lapack.dgelqf(&mm, &nn, a, &ldaa, tau, optimum, &lwork, &info)
            if info != 0:
                raise RuntimeError("the workspace query of dgelqf failed with info = {}".format(info))
            lapack.dorglq(&mm, &nn, &mm, a, &ldaa, tau, optimum + 1, &lwork, &info)
            if info != 0:
                raise RuntimeError("the workspace query of dorglq failed with info = {}".format(info))
            lwork = max(mm, <int> optimum[0], <int> optimum[1])
            work = <double *> check_malloc(lwork * sizeof(double))
            lapack.dgelqf(&mm, &nn, a, &ldaa, tau, work, &lwork, &info)
            if info != 0:
                raise RuntimeError("dgelqf failed with info = {}".format(info))
            diagonal = [fabs(a[i + ldaa * i]) for i in range(mm)]
            lapack.dorglq(&mm, &nn, &mm, a, &ldaa, tau, work, &lwork, &info)
            if info != 0:
                raise RuntimeError("dorglq failed with info = {}".format(info))

        for c in range(nn):
            for i in range(mm, ldaa):
                if not isnan(a[i + ldaa * c]):
                    raise RuntimeError("the row {} beyond the block changed".format(i))
        q = [[a[i + ldaa * c] for c in range(nn)] for i in range(mm)]
    finally:
        sig_free(a)
        sig_free(tau)
        sig_free(work)
        sig_free(scal)
        sig_free(scal_new)

    return diagonal, q


cdef tuple _check_cover_arguments(gp, k, twin, sigma):
    r"""
    Check the arguments ``(gp, k, twin, sigma)`` of
    :func:`_lyapunov_exponents_H_plus_cover_raw` and return ``(n, sigma,
    degree)``: the number of labels, the sheet permutations (``[[0]] * n``
    for ``sigma=None``) and the degree of the cover.
    """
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
    if gp[k - 1] == gp[2 * n - 1]:
        # the winner of a Zorich step has no loser on the other line
        raise ValueError("the two rightmost intervals of gp have the same label: "
                         "the generalized permutation is reducible")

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
        if not all(len(l) == degree and set(l) == sd for l in sigma):
            raise ValueError("sigma should be a list of lists of length d that are permutations of {0, 1, ..., d}")
    if degree == 0:
        raise ValueError("the degree of the cover must be positive")
    if n * degree > INT_MAX:
        # LAPACK takes its sizes as int
        raise ValueError("the dimension n * degree = {} exceeds the largest int {}".format(n * degree, INT_MAX))
    return n, sigma, degree


cdef list _check_dimensions(dimensions):
    r"""
    Check the argument ``dimensions`` of
    :func:`_lyapunov_exponents_H_plus_cover_raw` and return it as a list of
    Python integers.
    """
    try:
        dims = [index(d) for d in dimensions]
    except TypeError:
        dims = None
    if not dims or any(d < 0 for d in dims):
        raise ValueError("dimensions (={}) must be a non-empty list of non-negative integers".format(dimensions))
    return dims


def _check_run_arguments(nb_experiments, nb_iterations, teichmueller_time,
                         orthogonalization_time, orthogonalization, seed):
    r"""
    Check the counts, the orthogonalization and the seed of a run of
    :func:`_lyapunov_exponents_H_plus_cover_raw` and return them converted.

    A method that returns without a run, for want of a vector, calls it to
    refuse the same arguments as a run does. Both counts ``None`` pass: the
    caller decides whether they mean the default time.

    INPUT: the arguments of the same names of
    :func:`_lyapunov_exponents_H_plus_cover_raw`

    OUTPUT: the tuple ``(nb_experiments, nb_iterations, teichmueller_time,
    orthogonalization_time, orthogonalization, seed)``: the number of
    experiments as an integer, ``nb_iterations`` as given, the two times as
    floats (``teichmueller_time`` 0 for ``None``), the method as the integer
    value of its C enumeration, and the seed as an integer between 0 and
    `2^{64} - 1`, or ``None``, which is kept so that a check draws nothing
    from the random state of Sage.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _check_run_arguments
        sage: _check_run_arguments(4, None, 100, 16, 'auto', 1)
        (4, None, 100.0, 16.0, 0, 1)
        sage: _check_run_arguments(2, 2**10, None, 0, 'lapack', None)
        (2, 1024, 0.0, 0.0, 3, None)

    TESTS::

        sage: _check_run_arguments(0, None, 100, 16, 'auto', 1)
        Traceback (most recent call last):
        ...
        ValueError: the number of experiments (=0) must be positive
        sage: _check_run_arguments(4, 0, 100, 16, 'auto', 1)
        Traceback (most recent call last):
        ...
        ValueError: the number of iterations (=0) must be positive
        sage: _check_run_arguments(4, None, -1, 16, 'auto', 1)
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=-1) must be a positive finite real number
        sage: _check_run_arguments(4, None, 100, -1, 'auto', 1)
        Traceback (most recent call last):
        ...
        ValueError: orthogonalization_time (=-1) must be a non-negative finite real number
        sage: _check_run_arguments(4, None, 100, 16, 'x', 1)
        Traceback (most recent call last):
        ...
        ValueError: orthogonalization (='x') must be 'auto', 'gram-schmidt', 'householder' or 'lapack'
        sage: _check_run_arguments(4, None, 100, 16, 'auto', -1)
        Traceback (most recent call last):
        ...
        ValueError: seed (=-1) must be an integer between 0 and 2^64 - 1
    """
    nb_experiments = index(nb_experiments)
    if nb_experiments <= 0:
        raise ValueError("the number of experiments (={}) must be positive".format(nb_experiments))
    if nb_iterations is not None and nb_iterations <= 0:
        raise ValueError("the number of iterations (={}) must be positive".format(nb_iterations))
    time = _teichmueller_time_to_double(teichmueller_time)
    try:
        orth = float(orthogonalization_time)
    except (TypeError, ValueError):
        orth = float('nan')
    if not (orth >= 0 and not isinf(orth)):
        raise ValueError("orthogonalization_time (={}) must be a non-negative finite real number".format(
            orthogonalization_time))
    methods = {'auto': LYAPUNOV_ORTHOGONALIZATION_AUTO,
               'gram-schmidt': LYAPUNOV_ORTHOGONALIZATION_GRAM_SCHMIDT,
               'householder': LYAPUNOV_ORTHOGONALIZATION_HOUSEHOLDER,
               'lapack': LYAPUNOV_ORTHOGONALIZATION_LAPACK}
    try:
        method = methods[orthogonalization]
    except (KeyError, TypeError):
        raise ValueError("orthogonalization (={!r}) must be 'auto', 'gram-schmidt', "
                         "'householder' or 'lapack'".format(orthogonalization))
    if seed is not None:
        seed = _seed_to_uint64(seed)
    return nb_experiments, nb_iterations, time, orth, method, seed


def _lyapunov_exponents_H_plus_cover_raw(
        gp, k, twin, sigma,
        nb_experiments, nb_iterations,
        dimensions,
        np.ndarray[np.float64_t, ndim=3] projections,
        seed=None, first_experiment=0, teichmueller_time=None,
        orthogonalization_time=0, orthogonalization='auto'):
    r"""
    Return the raw sums of the experiments of :func:`lyapunov_exponents_H_plus_cover`.

    INPUT: the arguments of :func:`lyapunov_exponents_H_plus_cover`, checked
    in the same way, and

    - ``orthogonalization_time`` -- a non-negative finite real number
      (default: 0); see :func:`lyapunov_exponents_H_plus_cover`, whose
      default is a function of the input. A single vector without
      projections ignores it.

    - ``orthogonalization`` -- (default: ``'auto'``) the method that
      orthonormalizes the vectors: ``'gram-schmidt'``, ``'householder'``,
      ``'lapack'`` or ``'auto'``; see
      :func:`lyapunov_exponents_H_plus_cover`. A single vector without
      projections ignores it.

    OUTPUT: a triple ``(records, nb_failed, nb_capped)``:

    - ``records`` -- one record ``(steps, sums, steps_half, sums_half)`` per
      experiment kept, in the order of the experiments: the number of Zorich
      steps (each a maximal run of Rauzy steps with the same winner, the one
      in which the run stops at ``teichmueller_time`` counted as one) and
      the ``sum(dimensions) + 1`` raw sums (the
      Teichmüller time `T` of the orbit piece, then the sums of the
      logarithms of the growth of the vectors: of their squared norms, or of
      the L1 norm for a single vector without projections), at the end of
      the run and at the end of its half run

    - ``nb_failed`` -- the number of experiments left out for a NaN or an
      infinity in their sums, or for two equal lengths compared in a Zorich
      step (an event of probability about `2^{-64}` per Zorich step)

    - ``nb_capped`` -- the number of experiments left out for a final `T`
      below ``teichmueller_time``

    The half run is the run with ``nb_iterations // 2`` Zorich steps without
    ``teichmueller_time``, and the run up to ``teichmueller_time / 2``
    with it: the same orbit, stopped earlier. Its sums are the sums of the
    call with these parameters.

    EXAMPLES::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _lyapunov_exponents_H_plus_cover_raw
        sage: gp = [0, 1, 2, 3, 3, 2, 1, 0]
        sage: twin = [7, 6, 5, 4, 3, 2, 1, 0]
        sage: records, nb_failed, nb_capped = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**12, [2], None, seed=1)
        sage: len(records), nb_failed, nb_capped
        (2, 0, 0)
        sage: steps, sums, steps_half, sums_half = records[0]
        sage: steps, steps_half, len(sums), len(sums_half)
        (4096, 2048, 3, 3)

    The half run is the run with half the iterations::

        sage: half, _, _ = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**11, [2], None, seed=1)
        sage: [r[2:] for r in records] == [h[:2] for h in half]
        True

    With a Teichmüller time, the half run is the run up to half the time::

        sage: records, _, _ = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**14, [2], None, seed=1, teichmueller_time=100)
        sage: all(sums[0] >= 100 and steps < 2**14 for steps, sums, _, _ in records)
        True
        sage: half, _, _ = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**14, [2], None, seed=1, teichmueller_time=50)
        sage: [r[2:] for r in records] == [h[:2] for h in half]
        True

    Orthogonalizing the vectors less often changes the sums by rounding
    only::

        sage: records, _, _ = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**12, [2], None, seed=1)
        sage: sparse, _, _ = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**12, [2], None, seed=1,
        ....:     orthogonalization_time=0.5)
        sage: [r[0] for r in records] == [s[0] for s in sparse]
        True
        sage: [r[1][0] for r in records] == [s[1][0] for s in sparse]
        True
        sage: records == sparse
        False
        sage: all(abs(x - y) < 1e-8 * r[1][0]
        ....:     for r, s in zip(records, sparse) for x, y in zip(r[1], s[1]))
        True

    An experiment that reaches ``nb_iterations`` first is counted and left
    out::

        sage: _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**10, [2], None, seed=1, teichmueller_time=10**6)
        ([], 0, 2)

    Without a cap, a Teichmüller time alone::

        sage: records, nb_failed, nb_capped = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, None, [2], None, seed=1, teichmueller_time=100)
        sage: nb_failed, nb_capped, all(sums[0] >= 100 for _, sums, _, _ in records)
        (0, 0, True)

    TESTS::

        sage: _lyapunov_exponents_H_plus_cover_raw(gp, 4, twin, None, 2, None, [2], None, seed=1)
        Traceback (most recent call last):
        ...
        ValueError: give nb_iterations or teichmueller_time
        sage: _lyapunov_exponents_H_plus_cover_raw(gp, 4, twin, [[]] * 4, 2, 2**10, [2], None, seed=1)
        Traceback (most recent call last):
        ...
        ValueError: the degree of the cover must be positive
        sage: _lyapunov_exponents_H_plus_cover_raw(
        ....:     [0, 1, 1, 0], 1, [3, 2, 1, 0], None, 2, 2**10, [1], None, seed=1)
        Traceback (most recent call last):
        ...
        ValueError: the two rightmost intervals of gp have the same label: the generalized permutation is reducible

        sage: _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**10, [2], None, seed=1, orthogonalization_time=-1)
        Traceback (most recent call last):
        ...
        ValueError: orthogonalization_time (=-1) must be a non-negative finite real number
        sage: _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**10, [2], None, seed=1, orthogonalization_time=float('nan'))
        Traceback (most recent call last):
        ...
        ValueError: orthogonalization_time (=nan) must be a non-negative finite real number
        sage: _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**10, [2], None, seed=1, orthogonalization_time=float('inf'))
        Traceback (most recent call last):
        ...
        ValueError: orthogonalization_time (=inf) must be a non-negative finite real number
        sage: _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**10, [2], None, seed=1, orthogonalization='qr')
        Traceback (most recent call last):
        ...
        ValueError: orthogonalization (='qr') must be 'auto', 'gram-schmidt', 'householder' or 'lapack'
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
    cdef double *theta_half = NULL
    cdef size_t steps[2]
    cdef double *proj = NULL
    cdef size_t nb_iterations_c
    cdef double time_c
    cdef double orth_c
    cdef lyapunov_orthogonalization method_c
    cdef int code
    cdef Py_ssize_t nb_failed = 0
    cdef Py_ssize_t nb_capped = 0
    cdef np.ndarray[np.float64_t, ndim=1] flat_projections
    cdef lyapunov_lapack lapack
    _fill_lapack(&lapack)

    n, sigma, degree = _check_cover_arguments(gp, k, twin, sigma)
    size = n * degree

    dims = _check_dimensions(dimensions)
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

    nb_experiments, nb_iterations, time_c, orth_c, method, seed = _check_run_arguments(
        nb_experiments, nb_iterations, teichmueller_time, orthogonalization_time,
        orthogonalization, seed)
    method_c = <lyapunov_orthogonalization> <int> method
    if nb_iterations is None and teichmueller_time is None:
        raise ValueError("give nb_iterations or teichmueller_time")
    if nb_iterations is None:
        nb_iterations_c = SIZE_MAX
    else:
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
        theta_half = <double *> malloc(nn * sizeof(double))
        if theta == NULL or theta_half == NULL:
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

        records = []

        for e in range(nb_experiments):
            # the induction permutes the intervals and the entries of sigma:
            # each experiment starts from a fresh structure, so that it
            # depends on its stream only
            memcpy(s_data, s_init, degree * n * sizeof(size_t))
            qcc = <quad_cover *> new_quad_cover(gp_c, s, degree, nb_vectors, &lapack, method_c)
            if qcc == NULL:
                raise MemoryError("allocation failure in the computation of Lyapunov exponents")
            seed_quad_cover(qcc, seed_c, first_c + e)

            # the C calls between sig_on() and sig_off() allocate nothing: on
            # an interrupt, sig_on() jumps out of them and the finally clause
            # below releases every buffer
            sig_on()
            if mode == 0:
                code = top_lyapunov_exponents_H_plus(qcc, nb_iterations_c, time_c, theta, theta_half, steps)
            elif mode == 1:
                code = lyapunov_exponents_isotypic(qcc, nb_iterations_c, time_c, orth_c, theta, theta_half, steps,
                                                   nc, dim, proj)
            else:
                code = lyapunov_exponents_H_plus(qcc, nb_iterations_c, time_c, orth_c, theta, theta_half, steps)
            sig_off()
            free_quad_cover(&qcc)
            if code == LYAPUNOV_TIE:
                # two equal lengths in a Zorich step: the orbit is not
                # generic, and the experiment is not run again
                nb_failed += 1
                continue
            check_code(code)
            if any(isnan(theta[j]) or isinf(theta[j]) or isnan(theta_half[j]) or isinf(theta_half[j])
                   for j in range(nn)):
                nb_failed += 1
            elif time_c > 0 and theta[0] < time_c:
                nb_capped += 1
            else:
                records.append((steps[1], [theta[j] for j in range(nn)],
                                steps[0], [theta_half[j] for j in range(nn)]))
    finally:
        free(proj)
        free(dim)
        free_quad_cover(&qcc)
        free(s_init)
        free_generalized_permutation(&gp_c)
        free(s_data)
        free(s)
        free(theta_half)
        free(theta)
        free(t)
        free(p)

    return records, nb_failed, nb_capped


cdef int _rauzy_steps(quad_cover *qcc, int win_top, size_t j) noexcept:
    r"""
    Apply ``j`` single Rauzy steps, each with the winner on the top
    (``win_top``) or on the bottom; return 0 at the first step whose
    winner, read from the lengths, is on the other line, 1 otherwise.
    """
    cdef size_t i = 0
    while i < j:
        if (qcc.top.lab.length > qcc.bot.lab.length) != win_top:
            return 0
        rauzy_induction_H_plus_quad_cover(qcc)
        i += 1
    return 1


def _zorich_steps(gp, k, twin, sigma, lengths, vectors, nb_blocks=1, splits=None, single=False):
    r"""
    Run Zorich steps of the cover code, each the maximal run of Rauzy steps
    with the same winner, on integer lengths and vectors.

    A test hook: the lengths are not renormalized, so that integer lengths
    and vectors stay exact, and a block may be applied at once, by
    sub-blocks, or by its single Rauzy steps, to compare the three.

    INPUT:

    - ``gp``, ``k``, ``twin``, ``sigma`` -- the cover, as for
      :func:`_lyapunov_exponents_H_plus_cover_raw`

    - ``lengths`` -- the lengths of the labels, positive integers below
      `2^{53}` with equal totals on the top (the first ``k`` positions of
      ``gp``) and on the bottom

    - ``vectors`` -- for each label, a list of ``degree`` rows of ``m``
      integers below `2^{53}` in absolute value, the same ``m`` for every
      label, ``1 <= m <= n * degree``

    - ``nb_blocks`` -- (default: 1) the number of Zorich steps; the run stops
      earlier after a block that ends on a tie

    - ``splits`` -- (default: ``None``) a list of increasing positive integers:
      each block is applied by sub-blocks cut after these numbers of steps,
      those below its number of steps

    - ``single`` -- (default: ``False``) whether to apply each block by its
      single Rauzy steps instead

    OUTPUT: a pair ``(blocks, state)``:

    - ``blocks`` -- for each block, ``(side, case, n, tie)``: the line of the
      winner, ``'top'`` or ``'bot'``, the case, ``'A'`` (the twin of the
      winner on the other line) or ``'B'`` (on the line of the winner), the
      number of Rauzy steps and whether the run ends on a tie; with
      ``splits``, followed by the list of the lengths taken from the winner
      at the splits inside the block (by the block functions, or measured on
      the single steps)

    - ``state`` -- ``(top, bot, same, sigma, vectors, lengths)``: the lines
      left to right as pairs ``(label, orientation)``, the flags telling
      whether the two intervals of each label are on the same line, the
      sheet permutations, the vectors and the lengths of the labels

    EXAMPLES:

    On `H(2)`, one block of the top winner: its 3 losers lose 3 laps and
    one more step, as the 10 single steps::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _zorich_steps
        sage: gp = [0, 1, 2, 3, 3, 2, 1, 0]
        sage: twin = [7, 6, 5, 4, 3, 2, 1, 0]
        sage: V = [[[0, -3]], [[1, 5]], [[-5, -4]], [[3, -4]]]
        sage: blocks, state = _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], V)
        sage: blocks
        [('top', 'A', 10, False)]
        sage: state
        ([(0, 1), (1, 1), (2, 1), (3, 1)],
         [(3, -1), (0, -1), (2, -1), (1, -1)],
         [False, False, False, False],
         [[0], [0], [0], [0]],
         [[[0, -3]], [[1, 5]], [[-5, -4]], [[15, 5]]],
         [2, 4, 6, 2])
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], V, single=True) == (blocks, state)
        True

    The block cut after 4 and 7 steps, with the lengths taken from the
    winner at the cuts, as by the single steps::

        sage: b, s = _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], V, splits=[4, 7])
        sage: b
        [('top', 'A', 10, False, [14, 26])]
        sage: s == state
        True
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], V, splits=[4, 7], single=True) == (b, s)
        True

    A run that ends on a tie stops the blocks: ``36 = 3 * 12`` leaves a zero
    remainder, so that the last step of the third lap is a tie::

        sage: V = [[[0, 4]], [[-5, 3]], [[-2, -5]], [[-4, 1]]]
        sage: blocks, state = _zorich_steps(gp, 4, twin, None, [2, 4, 6, 36], V, nb_blocks=3)
        sage: blocks, state[-1]
        ([('top', 'A', 8, True)], [2, 4, 6, 6])
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 36], V, nb_blocks=3, single=True) == (blocks, state)
        True

    On `Q(1, 1, -1, -1)`, case B with one and two losers, then case A,
    without a cover and with a cover of degree 3::

        sage: gp = [0, 1, 2, 3, 3, 2, 1, 4, 4, 0]
        sage: twin = [9, 6, 5, 4, 3, 2, 1, 8, 7, 0]
        sage: lengths = [12, 18, 2, 8, 8]
        sage: V = [[[1, -4]], [[-2, -4]], [[3, 1]], [[-5, 4]], [[-4, -2]]]
        sage: blocks, state = _zorich_steps(gp, 5, twin, None, lengths, V, nb_blocks=4)
        sage: blocks
        [('bot', 'A', 1, False),
         ('top', 'B', 1, False),
         ('bot', 'B', 2, False),
         ('top', 'A', 7, False)]
        sage: state[-1]
        [4, 2, 2, 4, 2]
        sage: _zorich_steps(gp, 5, twin, None, lengths, V, nb_blocks=4, single=True) == (blocks, state)
        True
        sage: sigma = [[2, 0, 1], [0, 2, 1], [2, 0, 1], [1, 0, 2], [2, 1, 0]]
        sage: V = [[[-4, 4], [4, 5], [-2, 0]], [[-4, 3], [-4, 4], [-5, 4]],
        ....:      [[-2, 2], [5, 3], [1, 0]], [[2, 4], [2, 0], [-1, -2]],
        ....:      [[-3, -2], [-4, 4], [-1, 3]]]
        sage: blocks, state = _zorich_steps(gp, 5, twin, sigma, lengths, V, nb_blocks=4)
        sage: blocks == [('bot', 'A', 1, False), ('top', 'B', 1, False),
        ....:            ('bot', 'B', 2, False), ('top', 'A', 7, False)]
        True
        sage: state[3:]
        ([[0, 2, 1], [0, 2, 1], [1, 0, 2], [0, 2, 1], [2, 1, 0]],
         [[[-5, 2], [6, 5], [0, 4]],
          [[-24, -1], [14, 5], [7, 8]],
          [[1, 0], [5, 3], [-2, 2]],
          [[4, -4], [-4, -1], [2, -4]],
          [[-9, -1], [3, 3], [4, -1]]],
         [4, 2, 2, 4, 2])
        sage: _zorich_steps(gp, 5, twin, sigma, lengths, V, nb_blocks=4, single=True) == (blocks, state)
        True

    On the torus cover of an origami of 10 squares, one block of 142 steps
    with a single loser::

        sage: from surface_dynamics import Origami, iet
        sage: o = Origami('(1,2)(3,4)(5,6)(7,8)(9,10)', '(2,3)(4,5)(6,7)(8,9)')
        sage: c = iet.Permutation('a b', 'b a').cover([o.r(), o.u()])
        sage: sigma = [list(s) for s in c._permut_cover]
        sage: sigma
        [[1, 0, 3, 2, 5, 4, 7, 6, 9, 8], [0, 2, 1, 4, 3, 6, 5, 8, 7, 9]]
        sage: V = [[[2, 0], [2, -1], [4, -4], [-4, 3], [1, -3], [0, -3], [2, 1], [-5, 5], [-4, 3], [4, 0]],
        ....:      [[0, 0], [4, 2], [4, 2], [-4, -4], [-1, 2], [5, -4], [-5, -1], [5, 4], [5, 2], [-1, 1]]]
        sage: blocks, state = _zorich_steps([0, 1, 1, 0], 2, [3, 2, 1, 0], sigma, [1000, 7], V)
        sage: blocks, state[-1]
        ([('bot', 'A', 142, False)], [6, 7])
        sage: state[4][0]
        [[-282, -142], [-282, -143], [4, 138], [-4, 145], [-283, 139],
         [-284, 139], [2, -212], [-5, -208], [-288, -210], [-280, -213]]
        sage: _zorich_steps([0, 1, 1, 0], 2, [3, 2, 1, 0], sigma, [1000, 7], V, single=True) == (blocks, state)
        True
        sage: b, s = _zorich_steps([0, 1, 1, 0], 2, [3, 2, 1, 0], sigma, [1000, 7], V, splits=[50, 141])
        sage: b, s == state
        ([('bot', 'A', 142, False, [350, 987])], True)

    TESTS::

        sage: gp = [0, 1, 2, 3, 3, 2, 1, 0]
        sage: twin = [7, 6, 5, 4, 3, 2, 1, 0]
        sage: V = [[[1]], [[2]], [[3]], [[4]]]
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], V)[1][-1]
        [2, 4, 6, 2]
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], [[[1]], [[2]], [[3]]])
        Traceback (most recent call last):
        ...
        ValueError: vectors must be a list of n=4 lists of degree=1 rows
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], [[[1]], [[2]], [[3]], [[4, 5]]])
        Traceback (most recent call last):
        ...
        ValueError: the rows of vectors must hold 1 integers below 2^53 in absolute value
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], [[[1, 0, 0, 0, 0]]] * 4)
        Traceback (most recent call last):
        ...
        ValueError: the number of entries (=5) of a row must be between 1 and n * degree = 4
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], [[[1.5]], [[2]], [[3]], [[4]]])
        Traceback (most recent call last):
        ...
        ValueError: the rows of vectors must hold 1 integers below 2^53 in absolute value
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40, 1], V)
        Traceback (most recent call last):
        ...
        ValueError: lengths (=[2, 4, 6, 40, 1]) must be a list of n=4 positive integers below 2^53
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 0, 40], V)
        Traceback (most recent call last):
        ...
        ValueError: lengths (=[2, 4, 0, 40]) must be a list of n=4 positive integers below 2^53
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6.5, 40], V)
        Traceback (most recent call last):
        ...
        ValueError: lengths (=[2, 4, 6.50000000000000, 40]) must be a list of n=4 positive integers below 2^53
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 1/2, 40], V)
        Traceback (most recent call last):
        ...
        ValueError: lengths (=[2, 4, 1/2, 40]) must be a list of n=4 positive integers below 2^53
        sage: q_gp = [0, 1, 2, 3, 3, 2, 1, 4, 4, 0]
        sage: q_twin = [9, 6, 5, 4, 3, 2, 1, 8, 7, 0]
        sage: _zorich_steps(q_gp, 5, q_twin, None, [12, 18, 2, 8, 9], [[[1]]] * 5)
        Traceback (most recent call last):
        ...
        ValueError: the lengths of the top (=48) and of the bottom (=50) differ
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], V, nb_blocks=0)
        Traceback (most recent call last):
        ...
        ValueError: nb_blocks (=0) must be a positive integer
        sage: _zorich_steps(gp, 4, twin, None, [2, 4, 6, 40], V, splits=[4, 4])
        Traceback (most recent call last):
        ...
        ValueError: splits (=[4, 4]) must be a list of increasing positive integers
        sage: _zorich_steps(gp, 4, twin, [[0]] * 3, [2, 4, 6, 40], V)
        Traceback (most recent call last):
        ...
        ValueError: the length of sigma (=3) should be n=4
        sage: _zorich_steps(gp, 4, twin, [[]] * 4, [2, 4, 6, 40], V)
        Traceback (most recent call last):
        ...
        ValueError: the degree of the cover must be positive
        sage: _zorich_steps([0, 1, 1, 0], 1, [3, 2, 1, 0], None, [1, 1], [[[1]], [[2]]])
        Traceback (most recent call last):
        ...
        ValueError: the two rightmost intervals of gp have the same label: the generalized permutation is reducible
    """
    cdef int i
    cdef int *p = NULL
    cdef int *t = NULL
    cdef size_t **s = NULL
    cdef size_t *s_data = NULL
    cdef long double *lens_c = NULL
    cdef generalized_permutation *gp_c = NULL
    cdef quad_cover *qcc = NULL
    cdef zorich_block block
    cdef interval *iv
    cdef size_t degree, m, x, row, c, done, j
    cdef long double start_length
    cdef int code, ok
    cdef lyapunov_lapack lapack
    _fill_lapack(&lapack)

    n, sigma, degree_py = _check_cover_arguments(gp, k, twin, sigma)
    degree = degree_py
    bound = 1 << 53

    if (not isinstance(lengths, (tuple, list)) or len(lengths) != n or
            not all(isinstance(l, Integral) and 0 < l < bound for l in lengths)):
        raise ValueError("lengths (={}) must be a list of n={} positive integers below 2^53".format(lengths, n))
    lengths = [int(l) for l in lengths]
    top_total = sum(lengths[gp[i]] for i in range(k))
    bot_total = sum(lengths[gp[i]] for i in range(k, 2 * n))
    if top_total != bot_total:
        raise ValueError("the lengths of the top (={}) and of the bottom (={}) differ".format(top_total, bot_total))

    if (not isinstance(vectors, (tuple, list)) or len(vectors) != n or
            not all(isinstance(rows, (tuple, list)) and len(rows) == degree_py and
                    all(isinstance(r, (tuple, list)) for r in rows) for rows in vectors)):
        raise ValueError("vectors must be a list of n={} lists of degree={} rows".format(n, degree_py))
    m_py = len(vectors[0][0])
    if not 1 <= m_py <= n * degree_py:
        raise ValueError("the number of entries (={}) of a row must be between 1 and n * degree = {}".format(
            m_py, n * degree_py))
    if not all(len(r) == m_py and all(isinstance(a, Integral) and -bound < a < bound for a in r)
               for rows in vectors for r in rows):
        raise ValueError("the rows of vectors must hold {} integers below 2^53 in absolute value".format(m_py))
    m = m_py

    if not isinstance(nb_blocks, Integral) or nb_blocks <= 0:
        raise ValueError("nb_blocks (={}) must be a positive integer".format(nb_blocks))
    if splits is not None:
        if (not isinstance(splits, (tuple, list)) or
                not all(isinstance(a, Integral) and a > 0 for a in splits) or
                any(splits[i] >= splits[i + 1] for i in range(len(splits) - 1))):
            raise ValueError("splits (={}) must be a list of increasing positive integers".format(splits))
        cuts_all = [int(a) for a in splits]
    else:
        cuts_all = []

    blocks = []
    try:
        p = <int *> check_malloc(2 * n * sizeof(int))
        t = <int *> check_malloc(2 * n * sizeof(int))
        for i in range(2 * n):
            p[i] = gp[i]
            t[i] = twin[i]
        s = <size_t **> check_malloc(n * sizeof(size_t *))
        s_data = <size_t *> check_malloc(degree * n * sizeof(size_t))
        for i in range(n):
            s[i] = s_data + i * degree
            for c in range(degree):
                s[i][c] = sigma[i][c]
        lens_c = <long double *> check_malloc(n * sizeof(long double))
        for i in range(n):
            lens_c[i] = <long double> lengths[i]

        gp_c = new_generalized_permutation(p, t, k, n)
        if gp_c == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")
        qcc = new_quad_cover(gp_c, s, degree, m, &lapack, LYAPUNOV_ORTHOGONALIZATION_AUTO)
        if qcc == NULL:
            raise MemoryError("allocation failure in the computation of Lyapunov exponents")
        set_lengths(qcc, lens_c)
        for x in range(n):
            for row in range(degree):
                for c in range(m):
                    qcc.labels[x].v[c + m * row] = vectors[x][row][c]

        for _ in range(nb_blocks):
            check_code(zorich_plan(qcc, &block))
            cuts = [a for a in cuts_all if a < block.n] + [block.n]
            taken = []
            done = 0
            start_length = block.win.lab.length
            for a in cuts:
                j = a
                if single:
                    sig_on()
                    ok = _rauzy_steps(qcc, block.win_top, j - done)
                    sig_off()
                    if not ok:
                        raise RuntimeError("a single step of the block has the other winner")
                    if j < block.n:
                        taken.append(int(<double> (start_length - block.win.lab.length)))
                else:
                    sig_on()
                    code = zorich_apply(qcc, &block, j - done)
                    sig_off()
                    check_code(code)
                    if j < block.n:
                        taken.append(int(<double> zorich_taken(&block, j)))
                done = j
            if not single:
                check_code(zorich_finish(qcc, &block))
            entry = ('top' if block.win_top else 'bot', 'B' if block.case_b else 'A', block.n, bool(block.tie))
            if splits is not None:
                entry += (taken,)
            blocks.append(entry)
            if block.tie:
                break

        lines = []
        for side in range(2):
            line = []
            iv = qcc.top if side == 0 else qcc.bot
            while iv != NULL:
                line.append((<size_t> (iv.lab - qcc.labels), iv.orientation))
                iv = iv.prev
            lines.append(line[::-1])
        same = [bool(qcc.labels[x].same_interval) for x in range(n)]
        perms = [[qcc.labels[x].sigma[c] for c in range(degree)] for x in range(n)]
        vecs = [[[int(qcc.labels[x].v[c + m * row]) for c in range(m)] for row in range(degree)]
                for x in range(n)]
        lens = [int(<double> qcc.labels[x].length) for x in range(n)]
    finally:
        free_quad_cover(&qcc)
        free_generalized_permutation(&gp_c)
        sig_free(lens_c)
        sig_free(s_data)
        sig_free(s)
        sig_free(t)
        sig_free(p)

    return blocks, (lines[0], lines[1], same, perms, vecs, lens)


def lyapunov_exponents_H_plus_cover(
        gp, k, twin, sigma,
        nb_experiments, nb_iterations,
        dimensions,
        np.ndarray[np.float64_t, ndim=3] projections,
        seed=None, first_experiment=0, teichmueller_time=None,
        orthogonalization_time=None, orthogonalization='auto'):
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

    - ``nb_iterations`` -- the number of Zorich steps to perform, each a
      maximal run of Rauzy steps with the same winner; with
      ``teichmueller_time``, the maximal number of Zorich steps, or ``None``
      for no cap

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

    - ``teichmueller_time`` -- a positive real number or ``None``
      (default); the Teichmüller time of each experiment, which stops at
      the first Rauzy step at which it reaches it, inside a Zorich step
      then counted as one. The fluctuations of an
      experiment are of order `T^{-1/2}` and the Teichmüller time of a
      Rauzy step depends on the stratum, so that a given time gives a
      comparable precision on every stratum. ``nb_iterations`` is then a
      cap: an experiment that reaches it first is left out with a warning.
      ``nb_iterations`` and ``teichmueller_time`` can not both be ``None``:
      this function has no default time (the methods have one, see
      :meth:`~surface_dynamics.interval_exchanges.cover.PermutationCover.lyapunov_exponents_H_plus`)

    - ``orthogonalization_time`` -- a non-negative finite real number, or
      ``None`` (default) for the default interval below; with several
      vectors, or with projections, the vectors are orthogonalized (and
      projected) only once the Teichmüller time has grown by at least this
      amount since their last orthogonalization, and at the end of the half
      run and of the run; ``0`` orthogonalizes at every Rauzy step. The
      orbit, the Teichmüller time and the number of steps do not depend on
      it.

      Cost: an orthogonalization of `k` vectors of size `d` (the number of
      intervals times the degree of the cover) costs `O(d k^2)` operations,
      against `O(k)` for a step of Rauzy induction, and the Teichmüller time
      of a step decreases as the number of intervals grows; at every step the
      orthogonalization dominates the run as soon as `d` and `k` are large,
      and an interval of a few units of time removes most of its cost.

      Accuracy: over an interval `dT` the vectors separate by a factor
      `\exp(\mathrm{gap}\, dT)`, where `\mathrm{gap}` is the difference
      between the first and the last exponent computed, at most 2 since the
      exponents are normalized. A Householder LQ factorization (any
      ``orthogonalization`` but ``'gram-schmidt'``) loses orthogonality as
      `\epsilon \exp(\mathrm{gap}\, dT)`, `\epsilon` the unit roundoff of a
      ``double`` (about `1.1 \cdot 10^{-16}`): the loss stays far below the
      statistical error while `\mathrm{gap}\, dT` is a few units, and the
      results break down as `\mathrm{gap}\, dT` approaches
      `\log(1/\epsilon)`, about 36.

      Default: 16 when the vectors carry the non-negative exponents only,
      where the gap is at most 1, and 4 beyond, where the negative exponents
      bring the gap up to 2 and lose their accuracy sooner. It is 4 too on a
      cover without projections: such a run may carry two close exponents,
      an exponent of the base pulled back beside one of the cover, whose
      split follows any perturbation; a long interval gives it a signed bias,
      which the dispersion between the experiments does not show, and the
      input does not tell such a pair. This function does not know the
      number of non-negative exponents and takes 4; the methods know it.

    - ``orthogonalization`` -- (default: ``'auto'``) the method that
      orthonormalizes the vectors (each block of the vectors of a character
      with projections):

      - ``'gram-schmidt'`` -- the classical Gram-Schmidt process, with the
        fewest operations, whose loss of orthogonality grows as
        `\epsilon \exp(2\, \mathrm{gap}\, dT)` instead of
        `\epsilon \exp(\mathrm{gap}\, dT)` for an LQ factorization: it breaks
        down at half the interval

      - ``'householder'`` -- a Householder LQ factorization written in C,
        free of the fixed cost of each call of LAPACK

      - ``'lapack'`` -- the Householder LQ factorization ``dgelqf`` and
        ``dorglq`` of LAPACK

      - ``'auto'`` -- ``'householder'`` for a block of at most 22 vectors,
        ``'lapack'`` for a larger one

      A single vector without projections is never orthogonalized and
      ignores it.

    OUTPUT: a list of ``sum(dimensions) + 1`` lists, each with one value per
    experiment kept: the speed of the geodesic (its Teichmüller time per
    Zorich step, which converges as the run grows) first, then the
    exponents. An experiment with a NaN or an infinity, or with two equal
    lengths compared in a Zorich step, is not run again and is left out, as
    is an experiment that
    reaches ``nb_iterations`` before ``teichmueller_time``; a
    ``RuntimeWarning`` gives the number of each kind, and a
    ``RuntimeError`` is raised when no experiment is left. Each experiment
    starts from the given permutation with random lengths and random
    vectors drawn from its own stream, so that its values depend on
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

    Each experiment stopped at a Teichmüller time::

        sage: res = lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [2], None,
        ....:                                       seed=1, teichmueller_time=100)
        sage: [len(r) for r in res]
        [2, 2, 2]
        sage: res  # random
        [[0.0590, 0.0589], [0.98, 1.01], [0.32, 0.34]]

    The values are the ratios of the raw sums of the experiments, at the
    default interval 4 of this function::

        sage: from surface_dynamics.interval_exchanges.lyapunov_exponents import _lyapunov_exponents_H_plus_cover_raw
        sage: records, _, _ = _lyapunov_exponents_H_plus_cover_raw(
        ....:     gp, 4, twin, None, 2, 2**14, [2], None, seed=1, teichmueller_time=100,
        ....:     orthogonalization_time=4)
        sage: res == [[sums[0] / steps for steps, sums, _, _ in records]] + \
        ....:        [[sums[i] / (2 * sums[0]) for _, sums, _, _ in records] for i in (1, 2)]
        True

    TESTS::

        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1,
        ....:                                 teichmueller_time=0)
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=0) must be a positive finite real number
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1,
        ....:                                 teichmueller_time=-1)
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=-1) must be a positive finite real number
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1,
        ....:                                 teichmueller_time=float('inf'))
        Traceback (most recent call last):
        ...
        ValueError: teichmueller_time (=inf) must be a positive finite real number
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**10, [2], None, seed=1,
        ....:                                 teichmueller_time=10**6)
        Traceback (most recent call last):
        ...
        RuntimeError: all 2 experiments are left out: 0 failed (non-finite value or tie of two lengths) and 2 reached nb_iterations before teichmueller_time; raise nb_iterations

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
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, 2**14, [2.5], None)
        Traceback (most recent call last):
        ...
        ValueError: dimensions (=[2.50000000000000]) must be a non-empty list of non-negative integers
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, [[0]], 2, 2**14, [2], None)
        Traceback (most recent call last):
        ...
        ValueError: the length of sigma (=1) should be n=4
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
        sage: lyapunov_exponents_H_plus_cover(gp, 4, twin, None, 2, None, [2], None)
        Traceback (most recent call last):
        ...
        ValueError: give nb_iterations or teichmueller_time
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
    if orthogonalization_time is None:
        # the default reads the arguments, which are checked first so that an
        # invalid one raises the error of the raw function
        n, _, degree = _check_cover_arguments(gp, k, twin, sigma)
        dims = _check_dimensions(dimensions)
        # TODO: the function does not know p, the number of non-negative
        # exponents, so the default interval is always the short one, also
        # on a degree 1 cover with at most p vectors, where the long one
        # would do; p is the genus of the cover, which gp, twin and sigma
        # determine.
        orthogonalization_time = _default_orthogonalization_time(
            n, degree, sum(dims), None, 0 if projections is None else len(dims))
    records, nb_failed, nb_capped = _lyapunov_exponents_H_plus_cover_raw(
        gp, k, twin, sigma, nb_experiments, nb_iterations, dimensions,
        projections, seed, first_experiment, teichmueller_time,
        orthogonalization_time=orthogonalization_time,
        orthogonalization=orthogonalization)
    _report_failed_experiments(nb_failed, nb_experiments, nb_capped)

    nn = sum(index(d) for d in dimensions) + 1
    res = [[] for _ in range(nn)]
    for steps, sums, _, _ in records:
        res[0].append(sums[0] / steps)
        if projections is None and nn == 2:
            # a single vector without projections: L1 norms
            res[1].append(sums[1] / sums[0])
        else:
            # squared norms
            for j in range(1, nn):
                res[j].append(sums[j] / (2 * sums[0]))
    return res
