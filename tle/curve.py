"""Points on a short Weierstrass curve y^2 = x^3 + A*x + B over F_p2.

The point at infinity is `None`; an affine point is a `Point`. Every function
takes the curve explicitly. Arithmetic is affine, with one inversion per
operation: toy parameters, legibility over speed.
"""

import hashlib
from typing import NamedTuple, Optional

from tle import field as F
from tle.field import Fp2


class Curve(NamedTuple):
    p: int
    a: Fp2
    b: Fp2


class Point(NamedTuple):
    x: Fp2
    y: Fp2


MaybePoint = Optional[Point]


def is_on_curve(curve: Curve, point: MaybePoint) -> bool:
    if point is None:
        return True
    p = curve.p
    lhs = F.sqr(p, point.y)
    rhs = F.add(p, F.add(p, F.power(p, point.x, 3), F.mul(p, curve.a, point.x)), curve.b)
    return lhs == rhs


def is_canonical(curve: Curve, point: MaybePoint) -> bool:
    """Whether every coordinate is reduced, so the point has one encoding.

    The arithmetic reduces mod p as it goes and would accept x + k*p as x,
    but equality and serialisation compare the integers as they stand.
    """
    if point is None:
        return True
    return F.is_reduced(curve.p, point.x) and F.is_reduced(curve.p, point.y)


def negate(curve: Curve, point: MaybePoint) -> MaybePoint:
    if point is None:
        return None
    return Point(point.x, F.neg(curve.p, point.y))


def double(curve: Curve, point: MaybePoint) -> MaybePoint:
    if point is None:
        return None
    p = curve.p
    if F.is_zero(point.y):
        return None
    num = F.add(p, F.scale(p, F.sqr(p, point.x), 3), curve.a)
    slope = F.div(p, num, F.scale(p, point.y, 2))
    x3 = F.sub(p, F.sqr(p, slope), F.scale(p, point.x, 2))
    y3 = F.sub(p, F.mul(p, slope, F.sub(p, point.x, x3)), point.y)
    return Point(x3, y3)


def add(curve: Curve, left: MaybePoint, right: MaybePoint) -> MaybePoint:
    if left is None:
        return right
    if right is None:
        return left
    p = curve.p
    if left.x == right.x:
        if left.y == right.y:
            return double(curve, left)
        return None
    slope = F.div(p, F.sub(p, right.y, left.y), F.sub(p, right.x, left.x))
    x3 = F.sub(p, F.sub(p, F.sqr(p, slope), left.x), right.x)
    y3 = F.sub(p, F.mul(p, slope, F.sub(p, left.x, x3)), left.y)
    return Point(x3, y3)


def multiply(curve: Curve, scalar: int, point: MaybePoint) -> MaybePoint:
    """scalar * point, for any integer scalar."""
    if scalar < 0:
        return multiply(curve, -scalar, negate(curve, point))
    result: MaybePoint = None
    addend = point
    while scalar:
        if scalar & 1:
            result = add(curve, result, addend)
        addend = double(curve, addend)
        scalar >>= 1
    return result


def j_invariant(curve: Curve) -> Fp2:
    p = curve.p
    a_cubed_4 = F.scale(p, F.power(p, curve.a, 3), 4)
    discriminant = F.add(p, a_cubed_4, F.scale(p, F.sqr(p, curve.b), 27))
    return F.scale(p, F.div(p, a_cubed_4, discriminant), 1728)


def point_from_x_counter(curve: Curve, label: bytes, counter: int) -> Point:
    """The first point whose x comes from H(label || counter || attempt).

    Deterministic and public: the caller knows no discrete logarithm of the
    result, which is what makes it usable for the generator P.
    """
    p = curve.p
    width = (p.bit_length() + 7) // 8 + 16
    for attempt in range(1024):
        stream = hashlib.shake_256(
            label + b"|" + str(counter).encode() + b"|" + str(attempt).encode()
        ).digest(2 * width)
        x = Fp2(
            int.from_bytes(stream[:width], "big") % p,
            int.from_bytes(stream[width:], "big") % p,
        )
        rhs = F.add(p, F.add(p, F.power(p, x, 3), F.mul(p, curve.a, x)), curve.b)
        y = F.sqrt(p, rhs)
        if y is not None and not (F.is_zero(rhs) and F.is_zero(y)):
            return Point(x, y)
    raise ArithmeticError("no curve point found in 1024 attempts")


def hash_to_subgroup(curve: Curve, order: int, cofactor: int, label: bytes) -> Point:
    """A point of exact order `order`, derived publicly from `label`."""
    for counter in range(1024):
        candidate = multiply(curve, cofactor, point_from_x_counter(curve, label, counter))
        if candidate is not None and multiply(curve, order, candidate) is None:
            return candidate
    raise ArithmeticError("no point of the requested order found")
