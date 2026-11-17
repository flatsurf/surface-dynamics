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
