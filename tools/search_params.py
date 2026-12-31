"""Search toy primes p = 3 mod 4 with p + 1 = 2^a * N * f, N a large odd prime.

Toy parameters only: these are far below any security level, and exist so the
chaining and the pairing identity can be exercised end to end.
"""

import argparse
import random


def is_prime(n: int, rounds: int = 40) -> bool:
    if n < 2:
        return False
    for small in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % small == 0:
            return n == small
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        witness = random.randrange(2, n - 1)
        x = pow(witness, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def search(two_power: int, n_bits: int, max_cofactor: int, wanted: int) -> None:
    found = 0
    candidate = (1 << (n_bits - 1)) + 1
    while found < wanted:
        candidate += 2
        if not is_prime(candidate):
            continue
        for cofactor in range(1, max_cofactor + 1, 2):
            p = (1 << two_power) * candidate * cofactor - 1
            if p % 4 == 3 and is_prime(p):
                print(f"p = 2^{two_power} * {candidate} * {cofactor} - 1   "
                      f"({p.bit_length()} bits)\n    p = {p}\n    N = {candidate}")
                found += 1
                break


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--two-power", type=int, default=16)
    parser.add_argument("--n-bits", type=int, default=28)
    parser.add_argument("--max-cofactor", type=int, default=9)
    parser.add_argument("--count", type=int, default=3)
    args = parser.parse_args()
    search(args.two_power, args.n_bits, args.max_cofactor, args.count)
