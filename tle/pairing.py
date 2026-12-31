"""The Weil pairing on E[N], by Miller's algorithm.

The pairing is what makes an epoch key verifiable: for an isogeny f of degree d,
e_N(f(P), f(Q)) = e_N(P, Q)^d, so a published key can be checked against the
public walk without redoing the walk.
"""

from tle import curve as C
from tle import field as F
from tle.curve import Curve, MaybePoint, Point
from tle.field import Fp2


class Degenerate(Exception):
    """The evaluation point met a zero or a pole of the Miller function."""


def _line(curve: Curve, left: Point, right: Point, at: Point) -> Fp2:
    """The line through `left` and `right` (its tangent if equal), at `at`.

    Returns the value of l / v, the chord divided by the vertical through the
    sum, so that the quotient Miller needs comes out of one call.
    """
    p = curve.p
    if left.x == right.x and left.y != right.y:
        value = F.sub(p, at.x, left.x)
        if F.is_zero(value):
            raise Degenerate("evaluation point is on the vertical line")
        return value
    if left.x == right.x:
        if F.is_zero(left.y):
            value = F.sub(p, at.x, left.x)
            if F.is_zero(value):
                raise Degenerate("evaluation point is on the vertical line")
            return value
        slope = F.div(p, F.add(p, F.scale(p, F.sqr(p, left.x), 3), curve.a),
                      F.scale(p, left.y, 2))
    else:
        slope = F.div(p, F.sub(p, right.y, left.y), F.sub(p, right.x, left.x))
    total = C.add(curve, left, right)
    chord = F.sub(p, F.sub(p, at.y, left.y), F.mul(p, slope, F.sub(p, at.x, left.x)))
    if total is None:
        if F.is_zero(chord):
            raise Degenerate("evaluation point is on the chord")
        return chord
    vertical = F.sub(p, at.x, total.x)
    if F.is_zero(chord) or F.is_zero(vertical):
        raise Degenerate("evaluation point is on a zero or a pole")
    return F.div(p, chord, vertical)


def miller(curve: Curve, order: int, base: Point, at: Point) -> Fp2:
    """f_{order, base} evaluated at `at`, for `base` of order `order`."""
    p = curve.p
    value = F.ONE
    running = base
    for bit in bin(order)[3:]:
        value = F.mul(p, F.sqr(p, value), _line(curve, running, running, at))
        running = C.double(curve, running)
        if bit == "1":
            value = F.mul(p, value, _line(curve, running, base, at))
            running = C.add(curve, running, base)
    if running is not None:
        raise ValueError("base point does not have the stated order")
    return value


def weil(curve: Curve, order: int, left: Point, right: Point) -> Fp2:
    """e_N(left, right) for independent points of order N, N odd."""
    if order % 2 == 0:
        raise ValueError("this Weil pairing needs an odd order")
    p = curve.p
    numerator = miller(curve, order, left, right)
    denominator = miller(curve, order, right, left)
    return F.neg(p, F.div(p, numerator, denominator))
