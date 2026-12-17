"""Ordered sums of units in cubic algebras over prime-power rings."""

from math import isqrt


def _monic_div(f, g, p):
    """Polynomial quotient/remainder for monic g, ascending coefficients."""
    rem = [x % p for x in f]
    quot = [0] * max(0, len(f) - len(g) + 1)
    for i in reversed(range(len(quot))):
        quot[i] = rem[i + len(g) - 1]
        for j, c in enumerate(g):
            rem[i + j] = (rem[i + j] - quot[i] * c) % p
    return tuple(quot), tuple(rem[:len(g)-1])


def _factors(f, p):
    """Distinct monic irreducible factors. Only valid up through degree 3."""
    for r in range(p):
        g = (-r % p, 1)
        used = False
        while len(f) > 1:
            q, rem = _monic_div(f, g, p)
            if any(rem):
                break
            if not used:
                yield g
                used = True
            f = q
        if len(f) == 1:
            return
    yield f


def unit_pairs(p, cubic, target, exponent=1):
    """Count ordered units x, y satisfying x+y=target, modulus p**exponent.

    The quotient is by X^3+cubic[2]*X^2+cubic[1]*X+cubic[0].
    target also lists constant through quadratic coefficient, in that order.
    """
    if not isinstance(p, int) or p < 2 or any(p % i == 0 for i in range(2, isqrt(p)+1)):
        raise ValueError("p must be prime")
    if type(exponent) is not int or exponent < 1:
        raise ValueError("exponent must be a positive integer")
    cubic, target = tuple(cubic), tuple(target)
    if len(cubic) != 3 or len(target) != 3 or any(type(a) is not int for a in cubic+target):
        raise ValueError("cubic and target must each have three integer coefficients")
    f = tuple(a % p for a in cubic) + (1,)
    count, freedom = 1, 3 * exponent
    for factor in _factors(f, p):
        d = len(factor) - 1
        freedom -= d
        zero_target = not any(_monic_div(target, factor, p)[1])
        count *= p**d - 2 + int(zero_target)
    return count * p**freedom
