"""Reproduce the examples of Section 4.2 for fields of degree 2^n >= 8.

(ii)  Q(sqrt 3, sqrt 7, sqrt 11) admits a D8∘C4-extension although no element
      of Delta_K is a sum of two squares: theta = (6 + sqrt 3)(7 + 2 sqrt 7), a
      product of the D8-blocks for (3, 33) and (7, 21), works.
(iii) For n >= 3 the condition at infinity alone never prevents a G-extension
      (Proposition 3.8); for n <= 2 it can.
(iv)  The combinations of D8, Q8 and C4 x C2 (n = 2), and of D8 x C2, Q8 x C2,
      C4 x C2^2 and D8∘C4 (n = 3), that occur: 6 of 8 and 15 of 16, with an
      example field for each, and a search that never finds the others.
(v)   Q(sqrt 10, sqrt -11, sqrt 13, sqrt 14) admits every type with m <= 1 and
      none with m = 2; Q(sqrt -7, sqrt 10, sqrt 13, sqrt 34) admits I_2 and II_2
      and none with m = 1.

    python examples/reproduce_section4.py
"""

import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from mqext import MultiquadraticField, admitted_types, obstructions  # noqa: E402
from mqext.arith import INF, is_sum_of_two_squares, squarefree_part  # noqa: E402
from mqext.construct import d8_block  # noqa: E402
from mqext.forms import FormType  # noqa: E402

T = FormType.parse

# An example field for each combination of types that occurs (item (iv)).
COMBINATIONS_2 = ["I_1", "II_1", "III_0"]  # D8, Q8, C4 x C2
EXAMPLES_2 = {
    (): [3, -5],
    ("III_0",): [2, -3],
    ("II_1",): [6, 11],
    ("I_1",): [-1, -3],
    ("I_1", "III_0"): [-1, -2],
    ("I_1", "II_1", "III_0"): [2, 3],
}
COMBINATIONS_3 = ["I_1", "II_1", "III_0", "III_1"]  # D8 x C2, Q8 x C2, C4 x C2^2, D8∘C4
EXAMPLES_3 = {
    (): [23, 33, -35],
    ("I_1",): [-3, 7, 15],
    ("II_1",): [-19, -26, -33],
    ("III_0",): [2, 5, -21],
    ("III_1",): [-7, -15, -17],
    ("I_1", "II_1"): [14, 19, 33],
    ("I_1", "III_0"): [3, 13, -15],
    ("I_1", "III_1"): [-2, 6, 7],
    ("II_1", "III_1"): [30, 33, 43],
    ("III_0", "III_1"): [-2, 5, -21],
    ("I_1", "II_1", "III_0"): [5, 6, -13],
    ("I_1", "II_1", "III_1"): [-2, -3, 11],
    ("I_1", "III_0", "III_1"): [-1, 3, 5],
    ("II_1", "III_0", "III_1"): [10, 21, 33],
    ("I_1", "II_1", "III_0", "III_1"): [2, 3, -5],
}


def combination(K, names):
    adm = admitted_types(K, nicest=False)
    return tuple(name for name in names if T(name) in adm)


def random_fields(n, count, seed, bound=200):
    rng = random.Random(seed)
    pool = [x for x in range(-bound, bound + 1) if x not in (0, 1) and squarefree_part(x) == x]
    fields = []
    while len(fields) < count:
        try:
            fields.append(MultiquadraticField(rng.sample(pool, n)))
        except ValueError:
            pass
    return fields


def item_ii():
    print("(ii) Overlapping blocks over Q(√3, √7, √11)")
    K = MultiquadraticField([3, 7, 11])
    sums = [x for x in K.kummer_group() if x > 1 and is_sum_of_two_squares(x)]
    print(f"  elements of Δ_K that are sums of two squares: {sums or 'none'}")
    (t1, q1), (t2, q2) = d8_block(K, 3, 33), d8_block(K, 7, 21)
    q = q1 + q2
    print(f"  D8-blocks: {t1} for (3,33), {t2} for (7,21)")
    print(f"  θ = ({t1})({t2}) = {t1 * t2},  q_θ = {q},  type {q.type()} = {q.type().group(3)}")
    print(f"  K admits type III_1: {T('III_1') in admitted_types(K)}")
    return not sums and q.type() == T("III_1")


def item_iii(count=150):
    print("\n(iii) The real place stops mattering for n >= 3 (Proposition 3.8)")
    ok = True
    for n in (3, 4):
        hits = sum(1 for K in random_fields(n, count, seed=n)
                   for sets in obstructions(K).values() if (INF,) in sets)
        print(f"  n = {n}: {count} random fields, {hits} with {{∞}} as an obstruction set")
        ok &= hits == 0
    for d, name in (([-3], "III_0"), ([-1, 2], "II_1")):
        K = MultiquadraticField(d)
        print(f"  n = {K.n}: {K} has obstruction sets {obstructions(K)[T(name)]} for {name}")
    return ok


def item_iv(search=2000):
    print("\n(iv) Combinations of types")
    ok = True
    for n, names, examples, excluded in (
            (2, COMBINATIONS_2, EXAMPLES_2, lambda c: "II_1" in c and (("I_1" in c) != ("III_0" in c))),
            (3, COMBINATIONS_3, EXAMPLES_3, lambda c: c == ("II_1", "III_0"))):
        groups = [T(x).group(n) for x in names]
        print(f"  n = {n}: types {', '.join(f'{x} ({g})' for x, g in zip(names, groups))}")
        for combo, d in examples.items():
            got = combination(MultiquadraticField(d), names)
            ok &= got == combo
            print(f"    {str(list(combo)):38} e.g. {MultiquadraticField(d)}")
        print(f"    {len(examples)} of {2 ** len(names)} combinations occur")
        bad = [K for K in random_fields(n, search, seed=10 + n) if excluded(combination(K, names))]
        print(f"    {search} random fields: {len(bad)} with an excluded combination")
        ok &= not bad
    return ok


def item_v():
    print("\n(v) No monotonicity in m")
    ok = True
    for d, expect in (([10, -11, 13, 14], {"I_1", "II_1", "III_0", "III_1"}),
                      ([-7, 10, 13, 34], {"I_2", "II_2", "III_0"})):
        K = MultiquadraticField(d)
        adm = [Ty.name for Ty in admitted_types(K) if Ty.name != "I_0"]
        print(f"  {K} admits {', '.join(adm)}")
        ok &= set(adm) == expect
    return ok


def main():
    results = [item_ii(), item_iii(), item_iv(), item_v()]
    print("\nAll claims of Section 4.2 confirmed." if all(results) else "\nSOME CHECK FAILED")
    return all(results)


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
