"""Why the epoch key needs two verification equations, demonstrated.

Verifying `sk_n` against `Q_n` alone admits every point of the coset
`sk_n + <Q_n>`, because the Weil pairing is alternating. Each impostor decrypts
correctly, so the KEM never notices; but each is a free re-roll of `H(sk_n)`,
which the native chain in the README wants to use as randomness.

    python3 tools/grind_attack.py --tries 60000
"""

import argparse
import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tle import curve as C
from tle import field as F
from tle import pairing as W
from tle import scheme as S

TOY_P = 8796103835647
TOY_N = 134217893


def beacon(point) -> bytes:
    return hashlib.sha256(S.encode_point(TOY_P, point)).digest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tries", type=int, default=60000)
    parser.add_argument("--epoch", type=int, default=3)
    args = parser.parse_args()

    params = S.setup(TOY_P, TOY_N, 2, b"grind", beacon_seed=b"beacon")
    public_state = S.pathfinder_start(params)
    secret_state = S.evaluator_start(params)
    for _ in range(args.epoch):
        public_state = S.advance_epoch(params, public_state)
        secret_state = S.advance_epoch(params, secret_state)
    public = S.public_of(params, public_state)
    secret = S.secret_of(params, secret_state)[1]

    expected = F.power(TOY_P, params.g, S.degree_exponent(params, public.epoch))
    print(f"epoch {public.epoch}: the true key verifies under both equations: "
          f"{S.verify_key(params, public, secret)}")
    print(f"  honest H(sk_n) = {beacon(secret).hex()}")

    print(f"\ngrinding over the coset sk_n + <Q_n>, {args.tries} of {TOY_N} members:")
    candidate = secret
    best = (0, beacon(secret))
    fooled_single = 0
    for multiple in range(1, args.tries + 1):
        candidate = C.add(public.curve, candidate, public.q_point)
        if W.weil(public.curve, TOY_N, candidate, public.q_point) == expected:
            fooled_single += 1
        digest = beacon(candidate)
        if digest < best[1]:
            best = (multiple, digest)
    leading = (int.from_bytes(best[1], "big").bit_length())
    print(f"  best    H(sk_n + {best[0]}*Q_n) = {best[1].hex()}")
    print(f"          {256 - leading} leading zero bits, bought with {best[0]} tries")
    print(f"  members passing the single-equation check: {fooled_single} of {args.tries}")
    print(f"  members passing the two-equation check:    "
          f"{sum(1 for m in (1, 2, 7) if S.verify_key(params, public, C.add(public.curve, secret, C.multiply(public.curve, m, public.q_point))))} of 3 sampled")


if __name__ == "__main__":
    main()
