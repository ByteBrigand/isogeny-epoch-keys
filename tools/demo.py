"""End-to-end demonstration at toy parameters.

    python3 tools/demo.py --epochs 4 --target 3
"""

import argparse
import secrets
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tle import curve as C
from tle import scheme as S

TOY_P = 8796103835647
TOY_N = 134217893


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--epochs", type=int, default=4)
    parser.add_argument("--target", type=int, default=3)
    parser.add_argument("--steps-per-epoch", type=int, default=2)
    parser.add_argument("--message", default="the vote is: yes")
    args = parser.parse_args()
    if not 1 <= args.target <= args.epochs:
        raise SystemExit("--target must name one of the epochs walked")

    params = S.setup(TOY_P, TOY_N, args.steps_per_epoch, b"demo-walk",
                     beacon_seed=b"bitcoin block 0xdeadbeef")
    print(f"p = {TOY_P} ({TOY_P.bit_length()} bits), N = {TOY_N}, "
          f"T = {args.steps_per_epoch} steps per epoch")
    print(f"E_0: j = {C.j_invariant(params.curve).a}\n")

    print("pathfinder, running ahead of the clock:")
    state = S.pathfinder_start(params)
    publics = []
    for _ in range(args.epochs):
        state = S.advance_epoch(params, state)
        public = S.public_of(params, state)
        publics.append(public)
        print(f"  epoch {public.epoch}: E_n j = {C.j_invariant(public.curve).a}")

    target = publics[args.target - 1]
    message = args.message.encode()
    ciphertext = S.encrypt(params, target, message, secrets.randbelow(TOY_N - 1) + 1)
    print(f"\nencrypted {len(message)} bytes to epoch {target.epoch}: "
          f"{ciphertext.c2.hex()}\n")

    print("evaluator, doing the sequential work:")
    state = S.evaluator_start(params)
    for _ in range(args.epochs):
        state = S.advance_epoch(params, state)
        epoch, secret = S.secret_of(params, state)
        public = publics[epoch - 1]
        verdict = "verifies" if S.verify_key(params, public, secret) else "FAILS TO VERIFY"
        line = f"  epoch {epoch}: sk_n {verdict}"
        if epoch < target.epoch:
            line += "; too early to open"
        elif epoch == target.epoch:
            opened = S.decrypt(params, public.curve, secret, ciphertext)
            line += ("; opens: " + repr(opened)) if opened is not None else "; refused"
        else:
            # sk_n stays public once published, so the ciphertext stays open; the
            # later epochs' keys live on later curves and are no use for it.
            line += "; the epoch-%d key remains the one that opens it" % target.epoch
        print(line)


if __name__ == "__main__":
    main()
