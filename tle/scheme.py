"""Time-lock encryption to a future epoch, on the isogeny walk.

The walk is the clock: reaching epoch n costs n * steps_per_epoch sequential
2-isogenies. `sk_n = Phi_n(P)` is the epoch key, and the pairing identity
e_n(Phi(P), Phi(Q)) = e_0(P, Q)^deg makes it verifiable against the public
`(E_n, Q_n)` without redoing the walk.

The symmetric layer here is a stand-in: SHAKE256 as a stream cipher with an
HMAC-SHA256 tag, because this interpreter has no AEAD. It is not the AEAD the
design calls for and must be replaced before any real use.
"""

import hashlib
import hmac
from typing import NamedTuple, Optional, Tuple

from tle import curve as C
from tle import field as F
from tle import isogeny as G
from tle import pairing as W
from tle.curve import Curve, Point
from tle.field import Fp2
from tle.isogeny import WalkState


class Params(NamedTuple):
    """Everything public and fixed for the whole run."""
    curve: Curve              # E_0, of unknown endomorphism ring
    order: int                # N, the prime order of the pairing subgroup
    group_order: int          # p + 1, the order of E(F_p2) in each coordinate
    steps_per_epoch: int      # T
    label: bytes              # fixes which 2-isogeny each step takes
    q_point: Point            # Q in E_0[N], fixed at setup
    q2_point: Point           # Q', independent of Q, so that (Q, Q') is a basis
    p_point: Point            # P = HashToCurve(beacon seed), fixed after setup
    g: Fp2                    # e_0(P, Q)
    g2: Fp2                   # e_0(P, Q')


class EpochPublic(NamedTuple):
    """What the pathfinder publishes for an epoch.

    Both walked points are needed: one of them alone leaves the verification
    equation satisfied by a whole coset of size N (see `verify_key`).
    """
    epoch: int
    curve: Curve
    q_point: Point            # Q_n = Phi_n(Q)
    q2_point: Point           # Q'_n = Phi_n(Q')


class Ciphertext(NamedTuple):
    epoch: int
    c1: Point                 # r * Q_n, on E_n
    c2: bytes                 # sealed message
    tag: bytes


def setup(prime: int, order: int, steps_per_epoch: int, label: bytes,
          beacon_seed: bytes) -> Params:
    """Fix the public parameters.

    `beacon_seed` must come from public randomness published after E_0 and Q
    were fixed, so that nobody could have carried P along the walk in advance.
    """
    if prime % 4 != 3:
        raise ValueError("this field needs p = 3 mod 4")
    group_order = prime + 1
    if group_order % order != 0:
        raise ValueError("N must divide p + 1")
    if order % 2 == 0:
        raise ValueError("N must be odd")
    curve = Curve(prime, F.ONE, F.ZERO)   # y^2 = x^3 + x, supersingular for p = 3 mod 4
    cofactor = group_order // order
    q_point = C.hash_to_subgroup(curve, order, cofactor, b"Q|" + label)
    q2_point = C.hash_to_subgroup(curve, order, cofactor, b"Q2|" + label)
    p_point = C.hash_to_subgroup(curve, order, cofactor, b"P|" + beacon_seed)
    if W.weil(curve, order, q_point, q2_point) == F.ONE:
        raise ArithmeticError("Q and Q' are dependent; they must span E_0[N]")
    g = W.weil(curve, order, p_point, q_point)
    if g == F.ONE:
        raise ArithmeticError("P lies in <Q>; the KEM would have a trivial key")
    g2 = W.weil(curve, order, p_point, q2_point)
    return Params(curve, order, group_order, steps_per_epoch, label,
                  q_point, q2_point, p_point, g, g2)


def degree_exponent(params: Params, epoch: int) -> int:
    """d_n mod N, where d_n = 2^(n * T) is the degree of Phi_n."""
    return pow(2, epoch * params.steps_per_epoch, params.order)


def pathfinder_start(params: Params) -> WalkState:
    """The walk carrying Q and Q': what the pathfinder publishes ahead of time."""
    return G.start(params.curve, (params.q_point, params.q2_point))


def evaluator_start(params: Params) -> WalkState:
    """The walk carrying only P: the delay computation that yields sk_n."""
    return G.start(params.curve, (params.p_point,))


def advance_epoch(params: Params, state: WalkState) -> WalkState:
    return G.advance(state, params.group_order, params.label, params.steps_per_epoch)


def epoch_of(params: Params, state: WalkState) -> int:
    if state.taken % params.steps_per_epoch != 0:
        raise ValueError("the walk is part way through an epoch")
    return state.taken // params.steps_per_epoch


def public_of(params: Params, state: WalkState) -> EpochPublic:
    """Read (n, E_n, Q_n) off a pathfinder walk."""
    q_point, q2_point = state.carried
    if q_point is None or q2_point is None:
        raise ArithmeticError("a carried point was killed by the walk")
    return EpochPublic(epoch_of(params, state), state.curve, q_point, q2_point)


def secret_of(params: Params, state: WalkState) -> Tuple[int, Point]:
    """Read (n, sk_n) off an evaluator walk."""
    (p_point,) = state.carried
    if p_point is None:
        raise ArithmeticError("the carried point was killed by the walk")
    return epoch_of(params, state), p_point


def verify_key(params: Params, public: EpochPublic, secret: Point) -> bool:
    """Whether `secret` is *the* epoch key for `public`, checked by two pairings.

    One equation would not do. The Weil pairing is alternating, so
    e_n(Q_n, Q_n) = 1 and every point of the coset sk_n + <Q_n>, all N of them,
    satisfies e_n(X, Q_n) = g^(d_n). Those impostors still decrypt correctly,
    because C1 lies in <Q_n> and the stray factor cancels there too, but they
    make H(sk_n) grindable and so unusable as a beacon. Pairing against a second
    point that is independent of Q_n pins the key down: the map
    X -> (e_n(X, Q_n), e_n(X, Q'_n)) is injective on E_n[N].

    That pins the point, not its bytes: the arithmetic reduces mod p, so
    `y + k*p` for `y` would pass both pairings and hash differently. Only the
    canonical encoding is accepted, which also keeps the Miller loop's
    coordinate comparisons exact.
    """
    curve = public.curve
    if secret is None or not C.is_canonical(curve, secret):
        return False
    if not C.is_on_curve(curve, secret):
        return False
    if C.multiply(curve, params.order, secret) is not None:
        return False
    exponent = degree_exponent(params, public.epoch)
    try:
        against_q = W.weil(curve, params.order, secret, public.q_point)
        against_q2 = W.weil(curve, params.order, secret, public.q2_point)
    except W.Degenerate:
        return False
    return (against_q == F.power(curve.p, params.g, exponent)
            and against_q2 == F.power(curve.p, params.g2, exponent))


def _width(prime: int) -> int:
    return (prime.bit_length() + 7) // 8


def encode_fp2(prime: int, value: Fp2) -> bytes:
    width = _width(prime)
    return value.a.to_bytes(width, "big") + value.b.to_bytes(width, "big")


def encode_point(prime: int, point: Point) -> bytes:
    return encode_fp2(prime, point.x) + encode_fp2(prime, point.y)


def _kdf(prime: int, shared: Fp2, c1: Point, epoch: int) -> bytes:
    transcript = (b"tle-kem-v1|" + encode_fp2(prime, shared) + b"|"
                  + encode_point(prime, c1) + b"|" + str(epoch).encode())
    return hashlib.shake_256(transcript).digest(64)


def _keystream(key: bytes, length: int) -> bytes:
    return hashlib.shake_256(b"tle-stream-v1|" + key[:32]).digest(length)


def _tag(key: bytes, epoch: int, sealed: bytes) -> bytes:
    return hmac.new(key[32:], b"tle-tag-v1|" + str(epoch).encode() + b"|" + sealed,
                    hashlib.sha256).digest()


def _xor(left: bytes, right: bytes) -> bytes:
    return bytes(one ^ other for one, other in zip(left, right))


def encrypt(params: Params, public: EpochPublic, message: bytes,
            scalar: int) -> Ciphertext:
    """Encrypt to epoch n. `scalar` is r, which the caller must draw uniformly
    from [1, N) with a cryptographic source and never reuse."""
    if not 1 <= scalar < params.order:
        raise ValueError("the ephemeral scalar must lie in [1, N)")
    curve = public.curve
    c1 = C.multiply(curve, scalar, public.q_point)
    if c1 is None:
        raise ArithmeticError("the ephemeral scalar killed Q_n")
    exponent = (scalar * degree_exponent(params, public.epoch)) % params.order
    shared = F.power(curve.p, params.g, exponent)
    key = _kdf(curve.p, shared, c1, public.epoch)
    sealed = _xor(message, _keystream(key, len(message)))
    return Ciphertext(public.epoch, c1, sealed, _tag(key, public.epoch, sealed))


def decrypt(params: Params, curve: Curve, secret: Point,
            ciphertext: Ciphertext) -> Optional[bytes]:
    """Recover the message with the epoch key, or None if the tag does not match."""
    shared = W.weil(curve, params.order, secret, ciphertext.c1)
    key = _kdf(curve.p, shared, ciphertext.c1, ciphertext.epoch)
    if not hmac.compare_digest(_tag(key, ciphertext.epoch, ciphertext.c2), ciphertext.tag):
        return None
    return _xor(ciphertext.c2, _keystream(key, len(ciphertext.c2)))
