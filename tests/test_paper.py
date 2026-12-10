"""Checks against the paper.  Run with:  python -m unittest discover tests

The default run takes a few seconds.  Set MQEXT_SLOW=1 to include the rows of
Table 3 with n = 5 (about 30 seconds more).
"""

import os
import random
import sys
import unittest
from fractions import Fraction

from mqext import (FormType, MultiquadraticField, QuadForm, admitted_types, all_types,
                   check_generators, explicit_extension, obstructions, stats)
from mqext.arith import INF, is_sum_of_two_squares, squarefree_part
from mqext.construct import KElement, d8_block
from mqext.forms import pair_list

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "examples"))
import section4_2_examples as S4  # noqa: E402

T = FormType.parse
F = Fraction
SLOW = os.environ.get("MQEXT_SLOW") == "1"

# Table 2: the numbers e_n(T) of quadratic forms of each type (Theorem 6.1).
TABLE_2 = {
    1: {"I_0": 1, "III_0": 1},
    2: {"I_0": 1, "I_1": 3, "II_1": 1, "III_0": 3},
    3: {"I_0": 1, "I_1": 21, "II_1": 7, "III_0": 7, "III_1": 28},
    4: {"I_0": 1, "I_1": 105, "I_2": 280, "II_1": 35, "II_2": 168, "III_0": 15, "III_1": 420},
    5: {"I_0": 1, "I_1": 465, "I_2": 8680, "II_1": 155, "II_2": 5208, "III_0": 31,
        "III_1": 4340, "III_2": 13888},
}

# Table 3: P_n^{(k)}(T) for k = 0, ..., n.  Rows not listed are identically 1,
# except III_0, which is 1 - (k+1)/2^n (Theorem 6.5(1)).
TABLE_3 = {
    ("I_1", 2): "5/8 1/2 5/8",
    ("II_1", 2): "1/8 0 0",
    ("II_1", 3): "7/16 1/8 1/16 1/16",
    ("III_1", 3): "61/64 21/32 23/32 45/64",
    ("I_2", 4): "999/1024 123/128 999/1024 999/1024 999/1024",
    ("II_1", 4): "205/256 7/16 147/512 67/256 67/256",
    ("II_2", 4): "999/1024 91/128 771/1024 799/1024 811/1024",
    ("III_1", 4): "1 1 255/256 1 1",
    ("II_1", 5): "3931/4096 205/256 335/512 1253/2048 2485/4096 4979/8192",
    ("III_2", 5): "32763/32768 16375/16384 32761/32768 32763/32768 16381/16384 32757/32768",
}

# Table 4: w_T/h, then the exponents (proved >=, conjectured, proved <=).
TABLE_4 = {
    (1, "III_0"): ("1/2", "1/2", "1/2", "1/2"),
    (2, "I_1"): ("1/2", None, "3/2", "5/2"),
    (2, "II_1"): ("1/2", None, "3/2", "5/2"),
    (2, "III_0"): ("2/3", "1", "1", "1"),
    (3, "I_1"): ("4/7", None, "3", "5"),
    (3, "II_1"): ("4/7", None, "3", "5"),
    (3, "III_0"): ("5/7", "2", "2", "2"),
    (3, "III_1"): ("1/2", "1/2", "7/2", "23/4"),
    (4, "I_1"): ("3/5", None, "6", "10"),
    (4, "I_2"): ("1/2", None, "15/2", "55/4"),
    (4, "II_1"): ("3/5", None, "6", "10"),
    (4, "II_2"): ("1/2", None, "15/2", "55/4"),
    (4, "III_0"): ("11/15", "4", "4", "4"),
    (4, "III_1"): ("8/15", "1", "7", "23/2"),
}

# Further worked examples, used as regression tests: for each field, a tuple
# of generators satisfying Theorem 3.4, or a minimal obstruction set (a set of
# places whose conditions cannot be met together).
WORKED_EXAMPLES = [
    ([2, 3, 5], {"III_0": (2,), "I_1": (3, 6), "II_1": (2, 3), "III_1": (3, 6, 5)}),
    ([3, 7, 11], {"III_0": {3, 7, 11}, "I_1": (3, 33), "II_1": (21, 33), "III_1": (3, 77, 21)}),
    ([5, 6, -7], {"III_0": (5,), "I_1": (6, 30), "II_1": (5, 6), "III_1": {INF, 5, 7}}),
    ([6, -11, -13], {"III_0": {INF, 3, 11}, "I_1": {INF, 3, 11, 13}, "II_1": {INF, 13},
                     "III_1": (-66, -11, -13)}),
    ([11, -17, 30], {"III_0": {INF, 3, 11}, "I_1": {3, 5, 11, 17}, "II_1": (11, 30),
                     "III_1": {INF, 5, 17}}),
    ([-3, -5, -7], {"III_0": {INF, 3, 7}, "I_1": (-3, 21), "II_1": {INF, 7},
                    "III_1": {INF, 3, 5, 7}}),
    ([-1, 2, 3, 5], {"III_0": (2,), "I_1": (-1, 2), "II_1": (2, 3), "III_1": (-1, 2, 5),
                     "I_2": (-1, 2, -5, 6), "II_2": (-1, 2, 5, 6)}),
    ([10, -11, 13, 14], {"III_0": (10,), "I_1": (14, 35), "II_1": (10, 14),
                         "III_1": (-11, 14, 35), "I_2": {INF, 5, 11, 13},
                         "II_2": {INF, 5, 11, 13}}),
    ([-7, 10, 13, 34], {"III_0": (10,), "I_1": {INF, 5, 7, 13, 17},
                        "II_1": {INF, 5, 13, 17}, "III_1": {INF, 5, 7, 13, 17},
                        "I_2": (10, 13, -70, 85), "II_2": (-70, 85, 10, 13)}),
    ([2, -3, -5, 7, -13], {"III_0": (2,), "I_1": (2, 7), "II_1": {INF, 3, 5, 7, 13},
                           "III_1": (-3, 7, 2), "I_2": (-3, 7, -5, 14),
                           "II_2": (-3, -35, 2, -5), "III_2": (-3, 39, -5, 14, 2)}),
]


def fractions(s):
    return [F(x) for x in s.split()]


def random_fields(n, count, seed, bound=200):
    rng = random.Random(seed)
    pool = [x for x in range(-bound, bound + 1) if x not in (0, 1) and squarefree_part(x) == x]
    out = []
    while len(out) < count:
        try:
            out.append(MultiquadraticField(rng.sample(pool, n)))
        except ValueError:
            pass
    return out


def have_pari():
    try:
        import cypari2  # noqa: F401
        return True
    except ImportError:
        return False


class TestSection2(unittest.TestCase):
    def test_number_of_groups(self):
        # Theorem 2.6: exactly floor(3n/2) + 1 groups.
        for n in range(1, 11):
            self.assertEqual(len(all_types(n)), 3 * n // 2 + 1)

    def test_normal_form_round_trip(self):
        # normal_form() asserts internally that q equals its normal form in the
        # new linear forms; also check the character sum and rank (Theorem 2.4).
        n = 4
        for v in range(1 << len(pair_list(n))):
            q = QuadForm.from_vector(n, v)
            Ty = q.type()
            expected = {"I": 2 ** (n - Ty.m), "II": -(2 ** (n - Ty.m)), "III": 0}[Ty.family]
            self.assertEqual(q.character_sum(), expected)
            self.assertEqual(q.rank(), 2 * Ty.m)

    def test_groups(self):
        self.assertEqual(T("I_1").group(2), "D8")
        self.assertEqual(T("II_2").group(5), "D8∘Q8 × C2")
        self.assertEqual(T("III_1").group(4), "D8∘C4 × C2")
        self.assertEqual(T("I_0").group(3), "C2^4")


class TestSection4(unittest.TestCase):
    def test_table_1_classical_constructions(self):
        # Table 1: every classical type that a field admits has an explicit theta.
        for d in ([5], [65], [2, 3], [-1, 5], [3, 7], [5, 6], [-1, -2], [2, 5]):
            K = MultiquadraticField(d)
            for Ty in admitted_types(K):
                if Ty.name != "I_0":
                    r = explicit_extension(K, Ty)
                    self.assertIsNotNone(r, f"{K} {Ty}")
                    self.assertEqual(r[1].type(), Ty)

    def test_ii_overlapping_blocks(self):
        K = MultiquadraticField([3, 7, 11])
        self.assertFalse(any(x > 1 and is_sum_of_two_squares(x) for x in K.kummer_group()))
        (t1, q1), (t2, q2) = d8_block(K, 3, 33), d8_block(K, 7, 21)
        self.assertEqual(t1, KElement.from_terms(K, {1: 6, 3: 1}))
        self.assertEqual(t2, KElement.from_terms(K, {1: 7, 7: 2}))
        self.assertEqual((q1 + q2).type(), T("III_1"))
        self.assertIn(T("III_1"), admitted_types(K))

    def test_iii_real_place(self):
        # Proposition 3.8: for n >= 3, {inf} is never an obstruction set.
        for K in random_fields(3, 60, seed=1) + random_fields(4, 30, seed=2):
            for sets in obstructions(K).values():
                self.assertNotIn((INF,), sets, str(K))
        # ... but for n <= 2 it can be (the two exceptions).
        self.assertIn((INF,), obstructions(MultiquadraticField([-3]))[T("III_0")])
        self.assertIn((INF,), obstructions(MultiquadraticField([-1, 2]))[T("II_1")])

    def test_iv_combinations(self):
        for n, names, examples in ((2, S4.COMBINATIONS_2, S4.EXAMPLES_2),
                                   (3, S4.COMBINATIONS_3, S4.EXAMPLES_3)):
            self.assertEqual(len(examples), 6 if n == 2 else 15)
            for combo, d in examples.items():
                self.assertEqual(S4.combination(MultiquadraticField(d), names), combo, d)
        for K in random_fields(2, 300, seed=3):
            c = S4.combination(K, S4.COMBINATIONS_2)
            if "II_1" in c:
                self.assertEqual("I_1" in c, "III_0" in c, str(K))
        for K in random_fields(3, 300, seed=4):
            self.assertNotEqual(S4.combination(K, S4.COMBINATIONS_3), ("II_1", "III_0"), str(K))

    def test_v_no_monotonicity(self):
        def names(d):
            return {Ty.name for Ty in admitted_types(MultiquadraticField(d))} - {"I_0"}
        self.assertEqual(names([10, -11, 13, 14]), {"I_1", "II_1", "III_0", "III_1"})
        self.assertEqual(names([-7, 10, 13, 34]), {"I_2", "II_2", "III_0"})


class TestSection5(unittest.TestCase):
    def test_theorem_5_2_finite_check(self):
        cases, failures = stats.theorem_5_2_check()
        self.assertEqual(cases, 256)
        self.assertEqual(failures, [])


class TestSection6(unittest.TestCase):
    def test_table_2(self):
        for n, expected in TABLE_2.items():
            enum = {Ty.name: c for Ty, c in stats.orbit_sizes(n).items()}
            self.assertEqual(enum, expected, f"n = {n}")
            self.assertEqual({Ty.name: stats.orbit_size(n, Ty) for Ty in all_types(n)}, expected)

    def test_figure_1(self):
        p = {Ty.name: stats.proportion(8, Ty) for Ty in all_types(8)}
        self.assertEqual(sum(p.values()), 1)
        self.assertAlmostEqual(float(p["III_3"]), 0.4189, places=4)
        self.assertAlmostEqual(float(p["I_4"]), 0.2234, places=4)
        self.assertAlmostEqual(float(p["II_4"]), 0.1971, places=4)

    def test_lemma_6_3(self):
        # W_K from the local data agrees with W_K from the Hilbert symbols.
        for n in (1, 2, 3, 4, 5):
            for K in random_fields(n, 30, seed=10 + n):
                self.assertTrue(stats.same_kernel(stats.field_rows(K), K.phi_rows()), str(K))

    def check_table_3(self, ns):
        for n in ns:
            P = [stats.prime_model_probabilities(n, k) for k in range(n + 1)]
            self.P = P
            for Ty in all_types(n):
                got = [P[k][Ty] for k in range(n + 1)]
                if (Ty.name, n) in TABLE_3:
                    expected = fractions(TABLE_3[Ty.name, n])
                elif Ty.name == "III_0":
                    expected = [stats.prime_model_III0(n, k) for k in range(n + 1)]
                else:
                    expected = [1] * (n + 1)
                self.assertEqual(got, expected, f"{Ty} n = {n}")

    def test_table_3(self):
        self.check_table_3([2, 3, 4])

    @unittest.skipUnless(SLOW, "set MQEXT_SLOW=1 to check n = 5 (about 30 seconds)")
    def test_table_3_n5_and_theorem_6_5(self):
        self.check_table_3([5])
        P = [Pk[T("II_1")] for Pk in self.P]
        self.assertEqual(max(1 - x for x in P), F(1611, 4096))
        self.assertEqual(1 - P[0], F(165, 4096))

    def test_figure_2_monte_carlo(self):
        # P_{n,n} = P_n^{(0)}, so with t = n the estimates must be close to Table 3.
        for name, exact in (("III_0", F(3, 4)), ("I_1", F(5, 8)), ("II_1", F(1, 8))):
            est = stats.more_primes_probability(2, 2, T(name), samples=3000, seed=1)
            self.assertLess(abs(est - float(exact)), 0.03, name)

    def test_table_4(self):
        for (n, name), (rate, lo, conj, hi) in TABLE_4.items():
            Ty = T(name)
            self.assertEqual(stats.rate(n, Ty), F(rate))
            self.assertEqual(stats.discriminant_exponents(n, Ty),
                             (None if lo is None else F(lo), F(conj), F(hi)))


class TestWorkedExamples(unittest.TestCase):
    def test_generators_satisfy_theorem_3_4(self):
        for d, row in WORKED_EXAMPLES:
            K = MultiquadraticField(d)
            for name, entry in row.items():
                if isinstance(entry, tuple):
                    self.assertTrue(check_generators(K, T(name), entry), f"{K} {name} {entry}")

    def test_admitted_and_obstructions(self):
        for d, row in WORKED_EXAMPLES:
            K = MultiquadraticField(d)
            adm = admitted_types(K)
            obs = obstructions(K)
            for name, entry in row.items():
                Ty = T(name)
                if isinstance(entry, tuple):
                    self.assertIn(Ty, adm, f"{K} {name}")
                    self.assertTrue(check_generators(K, Ty, adm[Ty]))
                else:
                    self.assertNotIn(Ty, adm, f"{K} {name}")
                    self.assertIn(entry, [set(S) for S in obs[Ty]], f"{K} {name}")

    def test_several_obstruction_sets(self):
        # Minimal obstruction sets need not be unique: over
        # Q(sqrt-3, sqrt-5, sqrt-7) the type II_1 has three of them.
        K = MultiquadraticField([-3, -5, -7])
        found = sorted(sorted(map(str, S)) for S in obstructions(K)[T("II_1")])
        self.assertEqual(found, [["3", "7"], ["5", "7"], ["7", "inf"]])


@unittest.skipUnless(have_pari(), "cypari2 not installed")
class TestGaloisGroups(unittest.TestCase):
    def test_section_4_2_example(self):
        from mqext.verify import verify
        K = MultiquadraticField([3, 7, 11])
        theta = KElement.from_terms(K, {1: 6, 3: 1}) * KElement.from_terms(K, {1: 7, 7: 2})
        self.assertTrue(verify(theta, T("III_1")))

    def test_degree_32_blocks(self):
        from mqext.verify import verify
        K = MultiquadraticField([2, -3, -5, 7, -13])
        E = lambda t: KElement.from_terms(K, t)  # noqa: E731
        thetas = {
            "III_0": E({1: 2, 2: 1}),
            "I_1": E({1: 3, 2: 1}),
            "III_1": E({1: 2, 2: 1}) * E({1: 2, -3: 1}),
            "I_2": E({1: 2, -3: 1}) * E({1: 3, -5: 1}),
            "II_2": E({1: 2, 2: 1}) * E({1: 2, -3: 1}) * E({1: 5, -5: 1}),
            "III_2": E({1: 2, 2: 1}) * E({1: 6, -3: 1}) * E({1: 3, -5: 1}),
        }
        for name, theta in thetas.items():
            self.assertTrue(verify(theta, T(name)), name)

    def test_explicit_extensions(self):
        from mqext.verify import verify
        for d in ([2, 3], [5, 6], [-1, 5], [3, 7, 11], [2, 3, 5]):
            K = MultiquadraticField(d)
            adm = admitted_types(K)
            for Ty in all_types(K.n)[1:]:
                r = explicit_extension(K, Ty)
                if r is None:
                    continue
                self.assertIn(Ty, adm)
                self.assertTrue(verify(r[0], Ty), f"{K} {Ty}")


if __name__ == "__main__":
    unittest.main()
