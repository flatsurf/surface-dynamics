# *************************************************************************
# Copyright (C) 2015-2016 Charles Fougeron <charlesfougeron@gmail.com>
#                         Vincent Delecroix <20100.delecroix@gmail.com>
#
#  Distributed under the terms of the GNU General Public License (GPL)
#  as published by the Free Software Foundation; either version 2 of
#  the License, or (at your option) any later version.
#                  https://www.gnu.org/licenses/
# *************************************************************************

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
