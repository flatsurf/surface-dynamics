# *************************************************************************
# Copyright (C) 2015-2016 Charles Fougeron <charlesfougeron@gmail.com>
#                         Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
# *************************************************************************

from typing import NamedTuple


def mean_and_std_dev(l):
    r"""
    Return the mean and standard deviation of the floatting point numbers in
    the list ``l``.

    The implementation is very naive and should not be used for large list
    (>1000) of numbers.

    .. NOTE::

        mean and std are implemented in Sage but are quite buggy!
    """
    from math import sqrt
    m = sum(l) / len(l)
    if len(l) == 1:
        d = 0
    else:
        d = sum((x-m)**2 for x in l) / (len(l)-1)
    return m,sqrt(d)


def mean_and_standard_error(l):
    r"""
    Return the mean of the numbers in the list ``l`` and the standard error
    of this mean.

    The standard error is `s / \sqrt{n}` where `n` is the length of ``l``
    and `s` the sample standard deviation (with `n - 1` in the denominator
    of the variance). It estimates the standard deviation of the mean of
    `n` independent values with the same distribution.

    INPUT:

    - ``l`` -- a non-empty list of real numbers

    OUTPUT:

    A pair ``(m, e)`` made of the mean ``m`` and the standard error ``e``,
    a Python float. With a single value the standard error is not defined
    and ``e`` is ``nan``.

    EXAMPLES::

        sage: from surface_dynamics.misc.statistics import mean_and_standard_error
        sage: mean_and_standard_error([float(x) for x in [1, 2, 3, 4]])
        (2.5, 0.6454972243679028)
        sage: mean_and_standard_error([float(1)])
        (1.0, nan)

    TESTS::

        sage: mean_and_standard_error([])
        Traceback (most recent call last):
        ...
        ValueError: the standard error needs at least one value
    """
    from math import sqrt
    n = len(l)
    if n == 0:
        raise ValueError("the standard error needs at least one value")
    m = sum(l) / n
    if n == 1:
        return m, float('nan')
    d = sum((x - m)**2 for x in l) / (n - 1)
    return m, sqrt(d / n)


def ratio_and_standard_error(numerators, denominators):
    r"""
    Return the ratio of the sums of two lists and its standard error.

    The ratio is `R = \sum_e x_e / \sum_e y_e` where `x_e` are the
    ``numerators`` and `y_e` the ``denominators``. It is the mean of the
    ratios `x_e / y_e` weighted by `y_e`. The standard error is given by
    the delta method

    .. MATH::

        \frac{\sqrt{\sum_e (x_e - R y_e)^2 / (n (n - 1))}}{\sum_e y_e / n}

    where `n` is the number of pairs. It estimates the standard deviation of
    `R` when the pairs `(x_e, y_e)` are independent with the same
    distribution. When all the `y_e` are equal, `R` is the mean of the
    `x_e / y_e` and the error is `s / \sqrt{n}` with `s` their sample
    standard deviation (see :func:`mean_and_standard_error`).

    INPUT:

    - ``numerators``, ``denominators`` -- two lists of real numbers of the
      same non-empty length

    OUTPUT:

    A pair ``(R, e)`` of Python floats. With a single pair the standard
    error is not defined and ``e`` is ``nan``.

    EXAMPLES::

        sage: from surface_dynamics.misc.statistics import ratio_and_standard_error, mean_and_standard_error
        sage: ratio_and_standard_error([1.0, 2.0, 3.0, 4.0], [1.0, 1.0, 1.0, 1.0])
        (2.5, 0.6454972243679028)
        sage: ratio_and_standard_error([2.0, 4.0, 6.0, 8.0], [2.0, 2.0, 2.0, 2.0]) == mean_and_standard_error([1.0, 2.0, 3.0, 4.0])
        True

    With different denominators the ratios are weighted::

        sage: ratio_and_standard_error([1.0, 9.0], [1.0, 3.0])
        (2.5, 0.75)
        sage: ratio_and_standard_error([1.0], [2.0])
        (0.5, nan)

    TESTS::

        sage: ratio_and_standard_error([], [])
        Traceback (most recent call last):
        ...
        ValueError: the ratio needs at least one value
        sage: ratio_and_standard_error([1.0, 2.0], [1.0])
        Traceback (most recent call last):
        ...
        ValueError: the numerators and the denominators must have the same length
    """
    from math import sqrt
    n = len(numerators)
    if len(denominators) != n:
        raise ValueError("the numerators and the denominators must have the same length")
    if n == 0:
        raise ValueError("the ratio needs at least one value")
    total = float(sum(denominators))
    r = float(sum(numerators)) / total
    if n == 1:
        return r, float('nan')
    d = sum((x - r * y)**2 for x, y in zip(numerators, denominators))
    return r, sqrt(d / (n * (n - 1))) / (total / n)


def ratio_covariance(numerators, denominators):
    r"""
    Return the ratios of several lists of numerators over a common list of
    denominators, and the covariance matrix of these ratios.

    The ratio `i` is `R_i = \sum_e x_{i,e} / \sum_e y_e` where `x_{i,e}` are
    the numerators of the list `i` and `y_e` the ``denominators``. With
    `d_{i,e} = (x_{i,e} - R_i y_e) / \overline{y}`, `\overline{y}` the mean of
    the denominators, the covariance is given by the delta method

    .. MATH::

        C_{ij} = \frac{\sum_e d_{i,e} d_{j,e}}{n (n - 1)}

    where `n` is the number of experiments. Its diagonal is the square of the
    standard error of :func:`ratio_and_standard_error`, and for any vector
    `v` the number `v^T C v` is the square of the standard error of the ratio
    `\sum_i v_i R_i` of the summed numerators `\sum_i v_i x_{i,e}` over the
    denominators. It estimates the covariance of the ratios when the
    experiments are independent and have the same distribution.

    INPUT:

    - ``numerators`` -- a list of `k` lists of real numbers, each of the
      length of ``denominators``

    - ``denominators`` -- a non-empty list of real numbers

    OUTPUT:

    A pair ``(ratios, covariance)``: ``ratios`` is a list of `k` Python
    floats and ``covariance`` a list of `k` lists of `k` Python floats. With
    a single experiment the covariance is not defined and all its entries
    are ``nan``.

    EXAMPLES::

        sage: from surface_dynamics.misc.statistics import ratio_covariance, ratio_and_standard_error
        sage: ratios, C = ratio_covariance([[1.0, 9.0], [2.0, 2.0]], [1.0, 3.0])
        sage: ratios
        [2.5, 1.0]
        sage: C
        [[0.5625, -0.375], [-0.375, 0.25]]

    The error of the sum of the two ratios is the one of the sum of the
    numerators::

        sage: sum(C[i][j] for i in range(2) for j in range(2))
        0.0625
        sage: ratio_and_standard_error([3.0, 11.0], [1.0, 3.0])
        (3.5, 0.25)

    The diagonal is the square of the standard errors::

        sage: x, y = [1.0, 9.0, 4.0], [1.0, 3.0, 2.0]
        sage: (ratios, C) = ratio_covariance([x, [2.0, 2.0, 7.0]], y)
        sage: abs(C[0][0] - ratio_and_standard_error(x, y)[1]**2) < 1e-15
        True

    TESTS::

        sage: ratio_covariance([], [1.0, 2.0])
        ([], [])
        sage: ratio_covariance([[1.0], [3.0]], [2.0])
        ([0.5, 1.5], [[nan, nan], [nan, nan]])
        sage: ratio_covariance([[1.0, 2.0]], [])
        Traceback (most recent call last):
        ...
        ValueError: the ratio needs at least one value
        sage: ratio_covariance([[1.0, 2.0], [1.0]], [1.0, 2.0])
        Traceback (most recent call last):
        ...
        ValueError: the numerators and the denominators must have the same length

    The error of a sum agrees with the one computed on the summed
    numerators::

        sage: x1, x2, y = [1.0, 9.0, 4.0], [2.0, 2.0, 7.0], [1.0, 3.0, 2.0]
        sage: ratios, C = ratio_covariance([x1, x2], y)
        sage: s = [a + b for a, b in zip(x1, x2)]
        sage: v = sum(C[i][j] for i in range(2) for j in range(2))
        sage: abs(v - ratio_and_standard_error(s, y)[1]**2) < 1e-15
        True
    """
    n = len(denominators)
    if n == 0:
        raise ValueError("the ratio needs at least one value")
    for x in numerators:
        if len(x) != n:
            raise ValueError("the numerators and the denominators must have the same length")
    total = float(sum(denominators))
    ratios = [float(sum(x)) / total for x in numerators]
    k = len(ratios)
    if n == 1:
        nan = float('nan')
        return ratios, [[nan] * k for _ in range(k)]
    mean = total / n
    d = [[float(xe - r * ye) / mean for xe, ye in zip(x, denominators)]
         for x, r in zip(numerators, ratios)]
    scale = float(n * (n - 1))
    covariance = [[sum(a * b for a, b in zip(d[i], d[j])) / scale for j in range(k)]
                  for i in range(k)]
    return ratios, covariance


def ratio_gap_and_standard_error(numerators, denominators, numerators_half, denominators_half):
    r"""
    Return the difference of two ratios of sums and its standard error.

    The first ratio is `R = \sum_e x_e / \sum_e y_e` over the
    ``numerators`` `x_e` and ``denominators`` `y_e`, the second one is
    `R_h = \sum_e x^h_e / \sum_e y^h_e` over ``numerators_half`` and
    ``denominators_half``. The gap is `R - R_h`. Its standard error is given
    by the delta method on the `n` paired experiments

    .. MATH::

        d_e = \frac{x_e - R y_e}{\overline{y}} - \frac{x^h_e - R_h y^h_e}{\overline{y^h}},
        \qquad
        \sqrt{\frac{\sum_e d_e^2}{n (n - 1)}}

    where `\overline{y}` and `\overline{y^h}` are the means of the
    denominators. It estimates the standard deviation of the gap when the
    experiments are independent and each one provides its full and its half
    values.

    INPUT:

    - ``numerators``, ``denominators``, ``numerators_half``,
      ``denominators_half`` -- four lists of real numbers of the same
      non-empty length

    OUTPUT:

    A pair ``(gap, e)`` of Python floats. With a single experiment the
    standard error is not defined and ``e`` is ``nan``. When the half
    denominators sum to zero (a run too short to have a half), the second
    ratio is not defined and both values are ``nan``.

    EXAMPLES::

        sage: from surface_dynamics.misc.statistics import ratio_gap_and_standard_error, ratio_and_standard_error
        sage: ratio_gap_and_standard_error([1.0, 9.0], [1.0, 3.0], [1.0, 3.0], [1.0, 1.0])
        (0.5, 0.25)
        sage: ratio_gap_and_standard_error([1.0], [2.0], [1.0], [4.0])
        (0.25, nan)

    The gap is the difference of the two ratios::

        sage: x, y = [1.0, 9.0, 4.0], [1.0, 3.0, 2.0]
        sage: xh, yh = [1.0, 3.0, 1.0], [1.0, 1.0, 1.0]
        sage: ratio_gap_and_standard_error(x, y, xh, yh)[0] == ratio_and_standard_error(x, y)[0] - ratio_and_standard_error(xh, yh)[0]
        True

    TESTS::

        sage: ratio_gap_and_standard_error([], [], [], [])
        Traceback (most recent call last):
        ...
        ValueError: the ratio needs at least one value
        sage: ratio_gap_and_standard_error([1.0, 2.0], [1.0], [1.0, 2.0], [1.0, 2.0])
        Traceback (most recent call last):
        ...
        ValueError: the numerators and the denominators must have the same length
        sage: ratio_gap_and_standard_error([1.0, 2.0], [1.0, 2.0], [0.0, 0.0], [0.0, 0.0])
        (nan, nan)
    """
    from math import sqrt
    n = len(numerators)
    if not (len(denominators) == len(numerators_half) == len(denominators_half) == n):
        raise ValueError("the numerators and the denominators must have the same length")
    if n == 0:
        raise ValueError("the ratio needs at least one value")
    total = float(sum(denominators))
    total_half = float(sum(denominators_half))
    if total_half == 0:
        return float('nan'), float('nan')
    r = float(sum(numerators)) / total
    r_half = float(sum(numerators_half)) / total_half
    gap = r - r_half
    if n == 1:
        return gap, float('nan')
    mean = total / n
    mean_half = total_half / n
    d = sum(((x - r * y) / mean - (xh - r_half * yh) / mean_half)**2
            for x, y, xh, yh in zip(numerators, denominators, numerators_half, denominators_half))
    return gap, sqrt(d / (n * (n - 1)))


def growth_exponent_and_standard_error(numerators, denominators, numerators_half, denominators_half):
    r"""
    Return the exponent of the growth of a sum between two times and its
    standard error.

    With `S = \sum_e x_e`, `S_h = \sum_e x^h_e` the sums of the
    ``numerators`` and of the ``numerators_half``, and `U = \sum_e y_e`,
    `U_h = \sum_e y^h_e` the sums of the ``denominators`` and of the
    ``denominators_half``, the exponent is

    .. MATH::

        \alpha = \frac{\log(S / S_h)}{\log(U / U_h)}

    that is the exponent `\alpha` such that `S` grows like `U^\alpha`
    between the two times. Its standard error is given by the delta method
    on the `n` paired experiments: with `L = \log(U / U_h)` and the means
    `\overline{x} = S / n`, `\overline{x^h} = S_h / n`, `\overline{y} = U /
    n`, `\overline{y^h} = U_h / n`

    .. MATH::

        d_e = \frac{1}{L} \left(\frac{x_e}{\overline{x}} - \frac{x^h_e}{\overline{x^h}}
        - \alpha \left(\frac{y_e}{\overline{y}} - \frac{y^h_e}{\overline{y^h}}\right)\right),
        \qquad
        \sqrt{\frac{\sum_e d_e^2}{n (n - 1)}}.

    It estimates the standard deviation of `\alpha` when the experiments are
    independent and each one provides its values at the two times.

    INPUT:

    - ``numerators``, ``denominators``, ``numerators_half``,
      ``denominators_half`` -- four lists of real numbers of the same
      non-empty length

    OUTPUT:

    A pair ``(alpha, e)`` of Python floats. With a single experiment the
    standard error is not defined and ``e`` is ``nan``. When `S \leq 0`,
    `S_h \leq 0`, `U_h \leq 0` or `U = U_h` the logarithms are not defined
    and both values are ``nan``.

    EXAMPLES::

        sage: from surface_dynamics.misc.statistics import growth_exponent_and_standard_error
        sage: growth_exponent_and_standard_error([3.0, 5.0], [2.0, 2.0], [1.0, 1.0], [1.0, 1.0])
        (2.0, 0.360673760222240...)
        sage: _, e = growth_exponent_and_standard_error([3.0, 5.0], [2.0, 2.0], [1.0, 1.0], [1.0, 1.0])
        sage: abs(e - 0.25 / log(2.0)) < 1e-15
        True
        sage: growth_exponent_and_standard_error([4.0], [3.0], [2.0], [1.0])
        (0.6309297535714574, nan)

    TESTS:

    The undefined cases::

        sage: growth_exponent_and_standard_error([1.0, 2.0], [2.0, 2.0], [0.0, -1.0], [1.0, 1.0])
        (nan, nan)
        sage: growth_exponent_and_standard_error([1.0, 2.0], [2.0, 2.0], [1.0, 1.0], [2.0, 2.0])
        (nan, nan)

    The errors::

        sage: growth_exponent_and_standard_error([], [], [], [])
        Traceback (most recent call last):
        ...
        ValueError: the ratio needs at least one value
        sage: growth_exponent_and_standard_error([1.0, 2.0], [1.0], [1.0, 2.0], [1.0, 2.0])
        Traceback (most recent call last):
        ...
        ValueError: the numerators and the denominators must have the same length
    """
    from math import log, sqrt
    n = len(numerators)
    if not (len(denominators) == len(numerators_half) == len(denominators_half) == n):
        raise ValueError("the numerators and the denominators must have the same length")
    if n == 0:
        raise ValueError("the ratio needs at least one value")
    nan = float('nan')
    S = float(sum(numerators))
    S_h = float(sum(numerators_half))
    U = float(sum(denominators))
    U_h = float(sum(denominators_half))
    if S <= 0 or S_h <= 0 or U_h <= 0 or U <= 0 or U == U_h:
        return nan, nan
    L = log(U / U_h)
    alpha = log(S / S_h) / L
    if n == 1:
        return alpha, nan
    mx, mxh, my, myh = S / n, S_h / n, U / n, U_h / n
    d = sum(((float(x) / mx - float(xh) / mxh) - alpha * (float(y) / my - float(yh) / myh))**2
            for x, y, xh, yh in zip(numerators, denominators, numerators_half, denominators_half))
    return alpha, sqrt(d / (n * (n - 1))) / abs(L)


class ZeroTest(NamedTuple):
    r"""
    The test of a zero Lyapunov exponent.

    The norm of a vector with a zero exponent grows slower than any
    exponential of the Teichmüller time `T`: the logarithm of its norm grows
    like a power `T^\alpha` with `\alpha < 1`, while it grows like `T` for a
    positive exponent. The test compares the logarithms of the norm at the
    end of the run and at the end of its half.

    The fields are:

    - ``alpha`` -- the exponent of the growth of the logarithm of the norm
      between the half run and the full run (see
      :func:`growth_exponent_and_standard_error`)

    - ``error`` -- the standard error of ``alpha``

    - ``reference`` -- the value of ``alpha`` for a norm that grows like a
      power of `T`, whatever the power

    An ``alpha`` near 1 shows a positive exponent. An ``alpha`` near
    ``reference``, or near 0 when the norm stays bounded, is consistent with
    a zero exponent. A value in between is the mark of a positive exponent
    `\lambda` with `T \lambda` of the order of `\log T`: raise the
    Teichmüller time to separate it from zero. A small `T` raises ``alpha``
    above ``reference`` even for a zero exponent.

    EXAMPLES::

        sage: from surface_dynamics.misc.statistics import ZeroTest
        sage: t = ZeroTest(alpha=float(0.18), error=float(0.08), reference=float(0.15))
        sage: t
        ZeroTest(alpha=0.18, error=0.08, reference=0.15)
        sage: t.alpha - t.reference < 4 * t.error
        True
    """
    alpha: float
    error: float
    reference: float
