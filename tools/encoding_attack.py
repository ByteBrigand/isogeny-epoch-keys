"""verify_key accepts non-canonical encodings of sk_n, so H(sk_n) is grindable.

`Fp2` documents its coordinates as reduced representatives in [0, p), but
nothing enforces that on a received point: `is_on_curve`, `multiply` and the
Miller loop all reduce mod p as they go. So `sk_n` with `y.a + k*p` or
`y.b + k*p` in place of `y.a`, `y.b` is the same curve point, passes both
pairing equations, decrypts, and serialises to different bytes under
`encode_point` - a free re-roll of `H(sk_n)` for every k that still fits in
the fixed encoding width. The two-pairing fix does not help: it pins the point,
not its representation. Lifting x instead used to escape verify_key as
ZeroDivisionError: the last Miller step compares x as written and misses
that (N-1)X = -X.

verify_key now accepts only reduced coordinates, so this reports the attack
failing; the decryption count is the control that the lifted points are still
the key as far as the arithmetic is concerned.

    python3 tools/encoding_attack.py
"""

import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tle import scheme as S
from tle.curve import Point
from tle.field import Fp2

TOY_P = 8796103835647
TOY_N = 134217893


def beacon(point: Point) -> bytes:
    return hashlib.sha256(S.encode_point(TOY_P, point)).digest()


def lifts(value: int) -> range:
    """Every value + k*p, k >= 0, that encode_fp2 can still write."""
    limit = 1 << (8 * ((TOY_P.bit_length() + 7) // 8))
    return range(value, limit, TOY_P)


def verdict(params: S.Params, public: S.EpochPublic, point: Point) -> str:
    try:
        return "passes" if S.verify_key(params, public, point) else "rejected"
    except Exception as error:  # the finding is which exception escapes
        return f"raises {type(error).__name__}: {error}"


def main() -> None:
    params = S.setup(TOY_P, TOY_N, 2, b"grind", beacon_seed=b"beacon")
    public_state = S.pathfinder_start(params)
    secret_state = S.evaluator_start(params)
    for _ in range(3):
        public_state = S.advance_epoch(params, public_state)
        secret_state = S.advance_epoch(params, secret_state)
    public = S.public_of(params, public_state)
    secret = S.secret_of(params, secret_state)[1]

    message = b"to epoch three"
    ciphertext = S.encrypt(params, public, message, scalar=123456789)

    print(f"epoch {public.epoch}, p = {TOY_P}, encoding width "
          f"{(TOY_P.bit_length() + 7) // 8} bytes")
    print(f"control: honest sk_n {verdict(params, public, secret)}, "
          f"H = {beacon(secret).hex()[:24]}…")

    variants = [Point(secret.x, Fp2(a, b))
                for a in lifts(secret.y.a) for b in lifts(secret.y.b)]
    impostors = [v for v in variants if v != secret]
    passing = [v for v in impostors if S.verify_key(params, public, v)]
    decrypting = [v for v in impostors
                  if S.decrypt(params, public.curve, v, ciphertext) == message]
    digests = {beacon(v) for v in passing} | {beacon(secret)}
    best = min(digests)
    zeros = 256 - int.from_bytes(best, "big").bit_length()

    print(f"\nlifting y.a and y.b by multiples of p:")
    print(f"  distinct encodings of sk_n other than the honest one: {len(impostors)}")
    print(f"  passing verify_key (both pairings):                  {len(passing)}")
    print(f"  decrypting the epoch-{public.epoch} ciphertext (control):         {len(decrypting)}")
    print(f"  distinct H(sk_n) values on offer:                    {len(digests)}")
    print(f"  best H = {best.hex()[:24]}…  ({zeros} leading zero bits)")

    lifted_x = Point(Fp2(secret.x.a + TOY_P, secret.x.b), secret.y)
    print(f"\nlifting x.a by p instead: verify_key {verdict(params, public, lifted_x)}")
    print(f"BREAK: {'yes' if passing else 'no'} - "
          f"{len(passing)} non-canonical sk_n pass verify_key")


if __name__ == "__main__":
    main()
