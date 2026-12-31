"""Arithmetic in F_p and F_p2 = F_p(i), i^2 = -1, for p = 3 mod 4.

Elements of F_p2 are `Fp2` pairs (a, b) standing for a + b*i, with a and b
reduced representatives in [0, p). Every function takes the prime explicitly:
the field is a parameter, never module state.
"""

from typing import NamedTuple, Optional


class Fp2(NamedTuple):
    a: int
    b: int


ZERO = Fp2(0, 0)
ONE = Fp2(1, 0)
I = Fp2(0, 1)


def from_int(p: int, n: int) -> Fp2:
    return Fp2(n % p, 0)


def add(p: int, x: Fp2, y: Fp2) -> Fp2:
    return Fp2((x.a + y.a) % p, (x.b + y.b) % p)


def sub(p: int, x: Fp2, y: Fp2) -> Fp2:
    return Fp2((x.a - y.a) % p, (x.b - y.b) % p)


def neg(p: int, x: Fp2) -> Fp2:
    return Fp2((-x.a) % p, (-x.b) % p)


def mul(p: int, x: Fp2, y: Fp2) -> Fp2:
    return Fp2((x.a * y.a - x.b * y.b) % p, (x.a * y.b + x.b * y.a) % p)


def sqr(p: int, x: Fp2) -> Fp2:
    return Fp2((x.a * x.a - x.b * x.b) % p, (2 * x.a * x.b) % p)


def scale(p: int, x: Fp2, k: int) -> Fp2:
    """Multiply by a rational integer."""
    return Fp2((x.a * k) % p, (x.b * k) % p)


def inv(p: int, x: Fp2) -> Fp2:
    """Inverse of a nonzero element; raises on zero rather than returning one."""
    norm = (x.a * x.a + x.b * x.b) % p
    if norm == 0:
        raise ZeroDivisionError("inverse of zero in F_p2")
    n_inv = pow(norm, p - 2, p)
    return Fp2((x.a * n_inv) % p, (-x.b * n_inv) % p)


def div(p: int, x: Fp2, y: Fp2) -> Fp2:
    return mul(p, x, inv(p, y))


def power(p: int, x: Fp2, e: int) -> Fp2:
    """x**e for e >= 0, by square-and-multiply."""
    if e < 0:
        raise ValueError("negative exponent; invert first")
    result = ONE
    base = x
    while e:
        if e & 1:
            result = mul(p, result, base)
        base = sqr(p, base)
        e >>= 1
    return result


def is_reduced(p: int, x: Fp2) -> bool:
    """Whether both coordinates are the canonical representatives in [0, p)."""
    return 0 <= x.a < p and 0 <= x.b < p


def is_zero(x: Fp2) -> bool:
    return x.a == 0 and x.b == 0


def is_square_fp(p: int, a: int) -> bool:
    return a % p == 0 or pow(a % p, (p - 1) // 2, p) == 1


def sqrt_fp(p: int, a: int) -> Optional[int]:
    """A square root of a in F_p for p = 3 mod 4, or None if a is not a square."""
    a %= p
    if a == 0:
        return 0
    root = pow(a, (p + 1) // 4, p)
    return root if (root * root) % p == a else None


def sqrt(p: int, x: Fp2) -> Optional[Fp2]:
    """A square root of x in F_p2, or None if x is not a square.

    For x = a + b*i with b != 0 the two candidate real parts are (a +- n)/2
    where n^2 = a^2 + b^2; exactly one of them is a square in F_p.
    """
    if is_zero(x):
        return ZERO
    if x.b == 0:
        root = sqrt_fp(p, x.a)
        if root is not None:
            return Fp2(root, 0)
        root = sqrt_fp(p, (-x.a) % p)
        if root is None:
            raise ArithmeticError("neither a nor -a is a square in F_p")
        return Fp2(0, root)
    norm_root = sqrt_fp(p, (x.a * x.a + x.b * x.b) % p)
    if norm_root is None:
        return None
    half = pow(2, p - 2, p)
    for signed in (norm_root, (-norm_root) % p):
        real = ((x.a + signed) * half) % p
        real_root = sqrt_fp(p, real)
        if real_root is None or real_root == 0:
            continue
        imag = (x.b * pow(2 * real_root, p - 2, p)) % p
        return Fp2(real_root, imag)
    return None
