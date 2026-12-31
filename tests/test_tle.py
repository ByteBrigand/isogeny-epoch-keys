"""Tests for the toy time-lock encryption prototype. Stdlib unittest, no network.

Run from the repository root:  python3 -m unittest discover -s tests
"""

import secrets
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tle import curve as C
from tle import field as F
from tle import isogeny as G
from tle import pairing as W
from tle import scheme as S
from tle.curve import Curve
from tle.field import Fp2

SMALL_P = 431                       # p = 3 mod 4, used where the field alone is under test
TOY_P = 8796103835647               # 2^16 * 134217893 - 1
TOY_N = 134217893                   # the prime order of the pairing subgroup


def small_curve() -> Curve:
    return Curve(SMALL_P, F.ONE, F.ZERO)


def toy_curve() -> Curve:
    return Curve(TOY_P, F.ONE, F.ZERO)


class FieldTests(unittest.TestCase):
    def test_ring_laws_and_inverses(self) -> None:
        p = SMALL_P
        for a in range(0, p, 37):
            for b in range(0, p, 41):
                x = Fp2(a, b)
                y = Fp2(b, (a * 3) % p)
                self.assertEqual(F.mul(p, x, y), F.mul(p, y, x))
                self.assertEqual(F.sqr(p, x), F.mul(p, x, x))
                if not F.is_zero(x):
                    self.assertEqual(F.mul(p, x, F.inv(p, x)), F.ONE)

    def test_square_roots_round_trip(self) -> None:
        p = SMALL_P
        for a in range(p):
            x = Fp2(a, (a * 7) % p)
            root = F.sqrt(p, F.sqr(p, x))
            self.assertIsNotNone(root)
            self.assertEqual(F.sqr(p, root), F.sqr(p, x))

    def test_non_squares_report_themselves(self) -> None:
        """The control for the test above: half of F_p2* must have no root."""
        p = SMALL_P
        rootless = sum(1 for a in range(p) for b in range(p)
                       if not (a == 0 and b == 0)
                       and F.sqrt(p, Fp2(a, b)) is None)
        self.assertEqual(rootless, (p * p - 1) // 2)

    def test_inverse_of_zero_raises(self) -> None:
        with self.assertRaises(ZeroDivisionError):
            F.inv(SMALL_P, F.ZERO)


class CurveTests(unittest.TestCase):
    def test_supersingular_order_kills_every_point(self) -> None:
        curve = small_curve()
        for counter in range(10):
            point = C.point_from_x_counter(curve, b"order", counter)
            self.assertTrue(C.is_on_curve(curve, point))
            self.assertIsNone(C.multiply(curve, SMALL_P + 1, point))

    def test_group_laws(self) -> None:
        curve = small_curve()
        left = C.point_from_x_counter(curve, b"a", 0)
        right = C.point_from_x_counter(curve, b"b", 0)
        self.assertEqual(C.add(curve, left, right), C.add(curve, right, left))
        self.assertEqual(C.add(curve, C.add(curve, left, left), left),
                         C.multiply(curve, 3, left))
        self.assertIsNone(C.add(curve, left, C.negate(curve, left)))

    def test_j_invariant_of_the_starting_curve(self) -> None:
        self.assertEqual(C.j_invariant(small_curve()), F.from_int(SMALL_P, 1728))

    def test_hash_to_subgroup_has_the_exact_order(self) -> None:
        curve = toy_curve()
        cofactor = (TOY_P + 1) // TOY_N
        point = C.hash_to_subgroup(curve, TOY_N, cofactor, b"label")
        self.assertIsNotNone(point)
        self.assertIsNone(C.multiply(curve, TOY_N, point))


class IsogenyTests(unittest.TestCase):
    def test_velu_lands_on_its_codomain_and_is_a_homomorphism(self) -> None:
        curve = small_curve()
        for kernel in G.two_torsion(curve, SMALL_P + 1):
            step = G.two_isogeny(curve, kernel)
            self.assertIsNone(G.push(step, kernel))
            for counter in range(4):
                left = C.point_from_x_counter(curve, b"h1", counter)
                right = C.point_from_x_counter(curve, b"h2", counter)
                image_left = G.push(step, left)
                self.assertTrue(C.is_on_curve(step.codomain, image_left))
                self.assertEqual(
                    G.push(step, C.add(curve, left, right)),
                    C.add(step.codomain, image_left, G.push(step, right)),
                )

    def test_dual_step_composes_to_multiplication_by_two(self) -> None:
        """Up to the isomorphism between Velu's codomain model and E."""
        curve = small_curve()
        kernel = G.two_torsion(curve, SMALL_P + 1)[1]
        step = G.two_isogeny(curve, kernel)
        dual_x = G.dual_kernel_x(step, SMALL_P + 1)
        dual_kernel = next(k for k in G.two_torsion(step.codomain, SMALL_P + 1)
                           if k.x == dual_x)
        back = G.two_isogeny(step.codomain, dual_kernel)
        ratios = set()
        for counter in range(6):
            point = C.point_from_x_counter(curve, b"dual", counter)
            composite = G.push(back, G.push(step, point))
            doubled = C.multiply(curve, 2, point)
            ratios.add(F.div(SMALL_P, composite.x, doubled.x))
        self.assertEqual(len(ratios), 1, "composite is not an isomorphism times [2]")

    def test_two_torsion_is_exactly_three_points(self) -> None:
        self.assertEqual(len(G.two_torsion(small_curve(), SMALL_P + 1)), 3)

    def test_walk_is_deterministic_and_resumable(self) -> None:
        curve = toy_curve()
        point = C.hash_to_subgroup(curve, TOY_N, (TOY_P + 1) // TOY_N, b"walker")
        once = G.advance(G.start(curve, (point,)), TOY_P + 1, b"w", 4)
        twice = G.advance(G.advance(G.start(curve, (point,)), TOY_P + 1, b"w", 1),
                          TOY_P + 1, b"w", 3)
        self.assertEqual(once.curve, twice.curve)
        self.assertEqual(once.carried, twice.carried)
        self.assertEqual(once.taken, 4)


class PairingTests(unittest.TestCase):
    def setUp(self) -> None:
        self.curve = toy_curve()
        cofactor = (TOY_P + 1) // TOY_N
        self.left = C.hash_to_subgroup(self.curve, TOY_N, cofactor, b"P")
        self.right = C.hash_to_subgroup(self.curve, TOY_N, cofactor, b"Q")
        self.g = W.weil(self.curve, TOY_N, self.left, self.right)

    def test_pairing_is_a_nontrivial_root_of_unity(self) -> None:
        self.assertNotEqual(self.g, F.ONE)
        self.assertEqual(F.power(TOY_P, self.g, TOY_N), F.ONE)

    def test_bilinear(self) -> None:
        for a, b in ((2, 3), (5, 7), (12345, 67891), (TOY_N - 1, 2)):
            value = W.weil(self.curve, TOY_N,
                           C.multiply(self.curve, a, self.left),
                           C.multiply(self.curve, b, self.right))
            self.assertEqual(value, F.power(TOY_P, self.g, (a * b) % TOY_N))

    def test_degree_identity_along_the_walk(self) -> None:
        state = G.start(self.curve, (self.left, self.right))
        for taken in range(1, 5):
            state = G.advance(state, TOY_P + 1, b"identity", 1)
            image_left, image_right = state.carried
            self.assertEqual(
                W.weil(state.curve, TOY_N, image_left, image_right),
                F.power(TOY_P, self.g, pow(2, taken, TOY_N)),
            )


class SchemeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.params = S.setup(TOY_P, TOY_N, steps_per_epoch=2, label=b"test-walk",
                             beacon_seed=b"beacon")
        state = S.pathfinder_start(cls.params)
        cls.publics = []
        for _ in range(4):
            state = S.advance_epoch(cls.params, state)
            cls.publics.append(S.public_of(cls.params, state))
        state = S.evaluator_start(cls.params)
        cls.secrets = []
        for _ in range(4):
            state = S.advance_epoch(cls.params, state)
            cls.secrets.append(S.secret_of(cls.params, state)[1])

    def test_setup_rejects_bad_fields(self) -> None:
        with self.assertRaises(ValueError):
            S.setup(13, 7, 1, b"l", b"s")          # 13 = 1 mod 4
        with self.assertRaises(ValueError):
            S.setup(TOY_P, 7919, 1, b"l", b"s")    # 7919 does not divide p + 1

    def test_each_epoch_key_verifies(self) -> None:
        for public, secret in zip(self.publics, self.secrets):
            self.assertTrue(S.verify_key(self.params, public, secret))

    def test_a_key_from_another_epoch_is_rejected(self) -> None:
        for index, public in enumerate(self.publics):
            for other, secret in enumerate(self.secrets):
                if other != index:
                    self.assertFalse(S.verify_key(self.params, public, secret),
                                     f"key {other + 1} verified as epoch {index + 1}")

    def test_round_trip(self) -> None:
        target = self.publics[2]
        message = b"the vote is: yes"
        ciphertext = S.encrypt(self.params, target, message,
                               secrets.randbelow(TOY_N - 1) + 1)
        self.assertNotEqual(ciphertext.c2, message)
        self.assertEqual(
            S.decrypt(self.params, target.curve, self.secrets[2], ciphertext),
            message,
        )

    def test_a_tampered_ciphertext_is_refused(self) -> None:
        target = self.publics[1]
        ciphertext = S.encrypt(self.params, target, b"attack at dawn",
                               secrets.randbelow(TOY_N - 1) + 1)
        broken = ciphertext._replace(c2=b"attack at dusk")
        self.assertIsNone(
            S.decrypt(self.params, target.curve, self.secrets[1], broken))

    def test_the_ephemeral_scalar_must_be_in_range(self) -> None:
        for scalar in (0, TOY_N, TOY_N + 1):
            with self.assertRaises(ValueError):
                S.encrypt(self.params, self.publics[0], b"x", scalar)

    def test_setup_is_reproducible_but_the_beacon_moves_p(self) -> None:
        same = S.setup(TOY_P, TOY_N, 2, b"test-walk", b"beacon")
        self.assertEqual(same.p_point, self.params.p_point)
        self.assertEqual(same.g, self.params.g)
        other = S.setup(TOY_P, TOY_N, 2, b"test-walk", b"another beacon")
        self.assertNotEqual(other.p_point, self.params.p_point)
        self.assertEqual(other.q_point, self.params.q_point)


class BindingTests(unittest.TestCase):
    """The epoch key must be pinned down, not merely consistent.

    Verifying against Q_n alone admits the whole coset sk_n + <Q_n>. Those
    impostors decrypt correctly, so the encryption scheme does not notice them,
    but they are free re-rolls of H(sk_n) and ruin it as a beacon.
    """

    @classmethod
    def setUpClass(cls) -> None:
        cls.params = S.setup(TOY_P, TOY_N, steps_per_epoch=2, label=b"binding",
                             beacon_seed=b"beacon")
        state = S.pathfinder_start(cls.params)
        secret_state = S.evaluator_start(cls.params)
        for _ in range(3):
            state = S.advance_epoch(cls.params, state)
            secret_state = S.advance_epoch(cls.params, secret_state)
        cls.public = S.public_of(cls.params, state)
        cls.secret = S.secret_of(cls.params, secret_state)[1]

    def impostor(self, multiple: int):
        return C.add(self.public.curve, self.secret,
                     C.multiply(self.public.curve, multiple, self.public.q_point))

    def test_the_true_key_verifies(self) -> None:
        self.assertTrue(S.verify_key(self.params, self.public, self.secret))

    def test_one_equation_alone_would_accept_the_whole_coset(self) -> None:
        """The control: without the second pairing every impostor gets through."""
        exponent = S.degree_exponent(self.params, self.public.epoch)
        expected = F.power(TOY_P, self.params.g, exponent)
        for multiple in (1, 2, 7, 123456, TOY_N - 1):
            impostor = self.impostor(multiple)
            self.assertNotEqual(impostor, self.secret)
            self.assertEqual(
                W.weil(self.public.curve, TOY_N, impostor, self.public.q_point),
                expected,
                "the single-equation check was expected to be fooled here",
            )

    def test_two_equations_reject_every_impostor(self) -> None:
        for multiple in (1, 2, 7, 123456, TOY_N - 1):
            self.assertFalse(S.verify_key(self.params, self.public, self.impostor(multiple)),
                             f"impostor sk_n + {multiple}*Q_n verified")

    def test_impostors_still_decrypt_so_the_kem_is_unharmed(self) -> None:
        """Why this is a beacon bug and not an encryption bug."""
        message = b"the vote is: yes"
        ciphertext = S.encrypt(self.params, self.public, message,
                               secrets.randbelow(TOY_N - 1) + 1)
        for multiple in (1, 7, TOY_N - 1):
            self.assertEqual(
                S.decrypt(self.params, self.public.curve, self.impostor(multiple), ciphertext),
                message,
            )

    def lifted(self, coordinate: str, by: int):
        x, y = self.secret
        lift = {"x.a": (Fp2(x.a + by, x.b), y), "x.b": (Fp2(x.a, x.b + by), y),
                "y.a": (x, Fp2(y.a + by, y.b)), "y.b": (x, Fp2(y.a, y.b + by))}
        return C.Point(*lift[coordinate])

    def test_non_canonical_encodings_are_still_the_key_to_the_arithmetic(self) -> None:
        """The control: a lifted y is on the curve and decrypts, so only the
        canonical check stands between it and a re-roll of H(sk_n)."""
        message = b"the vote is: yes"
        ciphertext = S.encrypt(self.params, self.public, message,
                               secrets.randbelow(TOY_N - 1) + 1)
        for coordinate in ("y.a", "y.b"):
            lifted = self.lifted(coordinate, TOY_P)
            self.assertTrue(C.is_on_curve(self.public.curve, lifted))
            self.assertNotEqual(S.encode_point(TOY_P, lifted),
                                S.encode_point(TOY_P, self.secret))
            self.assertEqual(
                S.decrypt(self.params, self.public.curve, lifted, ciphertext), message)

    def test_non_canonical_encodings_are_rejected(self) -> None:
        for coordinate in ("x.a", "x.b", "y.a", "y.b"):
            for by in (TOY_P, 5 * TOY_P, -TOY_P):
                self.assertFalse(
                    S.verify_key(self.params, self.public, self.lifted(coordinate, by)),
                    f"sk_n with {coordinate} + {by} verified")

    def test_setup_requires_a_basis(self) -> None:
        self.assertNotEqual(
            W.weil(self.params.curve, TOY_N, self.params.q_point, self.params.q2_point),
            F.ONE,
            "Q and Q' must span E_0[N]",
        )


if __name__ == "__main__":
    unittest.main()
