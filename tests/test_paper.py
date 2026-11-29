"""Checks against the paper.  Run with:  python -m unittest discover tests"""

import unittest
from collections import Counter

from mqext import (FormType, MultiquadraticField, QuadForm, admitted_types,
                   all_types, check_generators, explicit_extension, obstructions)
from mqext.arith import INF
from mqext.construct import KElement
from mqext.forms import pair_list

T = FormType.parse

# Table 1: the numbers e_n(T) of quadratic forms of each type.
TABLE1 = {
    1: {"I_0": 1, "III_0": 1},
    2: {"I_0": 1, "I_1": 3, "II_1": 1, "III_0": 3},
    3: {"I_0": 1, "I_1": 21, "II_1": 7, "III_0": 7, "III_1": 28},
    4: {"I_0": 1, "I_1": 105, "I_2": 280, "II_1": 35, "II_2": 168, "III_0": 15, "III_1": 420},
    5: {"I_0": 1, "I_1": 465, "I_2": 8680, "II_1": 155, "II_2": 5208, "III_0": 31,
        "III_1": 4340, "III_2": 13888},
}

# Tables 3-5: generators (a tuple) or an obstruction set (a set of places).
TABLES = [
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


class TestForms(unittest.TestCase):
    def test_table1_counts(self):
        for n, expected in TABLE1.items():
            N = len(pair_list(n))
            c = Counter(QuadForm.from_vector(n, v).type().name for v in range(1 << N))
            self.assertEqual(dict(c), expected, f"n = {n}")

    def test_normal_form_round_trip(self):
        # normal_form() asserts internally that q equals its normal form in the
        # new linear forms; also check the character sum (Theorem 2.4).
        n = 4
        for v in range(1 << len(pair_list(n))):
            q = QuadForm.from_vector(n, v)
            Ty = q.type()
            S = q.character_sum()
            expected = {"I": 2 ** (n - Ty.m), "II": -(2 ** (n - Ty.m)), "III": 0}[Ty.family]
            self.assertEqual(S, expected)
            self.assertEqual(q.rank(), 2 * Ty.m)

    def test_groups(self):
        self.assertEqual(T("I_1").group(2), "D8")
        self.assertEqual(T("II_2").group(5), "D8∘Q8 × C2")
        self.assertEqual(T("III_1").group(4), "D8∘C4 × C2")
        self.assertEqual(T("I_0").group(3), "C2^4")


class TestTables(unittest.TestCase):
    def test_paper_generators_satisfy_theorem_3_4(self):
        for d, row in TABLES:
            K = MultiquadraticField(d)
            for name, entry in row.items():
                if isinstance(entry, tuple):
                    self.assertTrue(check_generators(K, T(name), entry), f"{K} {name} {entry}")

    def test_admitted_and_obstructions(self):
        for d, row in TABLES:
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

    def test_extra_obstruction_sets(self):
        # Minimal obstruction sets need not be unique: over
        # Q(sqrt-3, sqrt-5, sqrt-7) the type II_1 has three of them.
        K = MultiquadraticField([-3, -5, -7])
        found = sorted(sorted(map(str, S)) for S in obstructions(K)[T("II_1")])
        self.assertEqual(found, [["3", "7"], ["5", "7"], ["7", "inf"]])


class TestConstructions(unittest.TestCase):
    def test_degree_32_blocks(self):
        # Section 4.2, degree 32: the blocks and their forms.
        K = MultiquadraticField([2, -3, -5, 7, -13])
        E = lambda t: KElement.from_terms(K, t)
        thetas = {
            "III_0": E({1: 2, 2: 1}),
            "I_1": E({1: 3, 2: 1}),
            "III_1": E({1: 2, 2: 1}) * E({1: 2, -3: 1}),
            "I_2": E({1: 2, -3: 1}) * E({1: 3, -5: 1}),
            "II_2": E({1: 2, 2: 1}) * E({1: 2, -3: 1}) * E({1: 5, -5: 1}),
            "III_2": E({1: 2, 2: 1}) * E({1: 6, -3: 1}) * E({1: 3, -5: 1}),
        }
        for name, theta in thetas.items():
            self.assertFalse(theta.is_zero())
        try:
            import cypari2  # noqa: F401
            from mqext.verify import verify
        except ImportError:
            self.skipTest("cypari2 not installed")
        for name, theta in thetas.items():
            self.assertTrue(verify(theta, T(name)), name)

    def test_explicit_extensions_verified(self):
        try:
            import cypari2  # noqa: F401
            from mqext.verify import verify
        except ImportError:
            self.skipTest("cypari2 not installed")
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
