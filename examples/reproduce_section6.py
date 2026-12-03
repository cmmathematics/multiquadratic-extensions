"""Reproduce the tables and figures of Section 6.

    python examples/reproduce_section6.py                 # Tables 2-4, Figure 1, Table 3 for n <= 4
    python examples/reproduce_section6.py --n5            # also n = 5 in Table 3 (about 30 seconds)
    python examples/reproduce_section6.py --monte-carlo   # also the estimates of Figure 2

* Table 2 and Theorem 6.1: the numbers e_n(T) of forms of each type, n <= 5.
* Figure 1 and Corollary 6.2: the proportions p_8(T) of the 13 groups for n = 8.
* Table 3 and Theorem 6.5: the probabilities P_n^{(k)}(T) for
  Q(sqrt(+-p_1), ..., sqrt(+-p_n)) with k negative signs.  Rows that are
  identically 1 are omitted, and III_0 is given by Theorem 6.5(1).
* Figure 2 and Theorem 6.7: Monte Carlo estimates of P_{n,t}(T).
* Table 4: the exponents of Theorem 6.8 and Conjecture 6.9.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from mqext import stats  # noqa: E402
from mqext.forms import FormType, all_types  # noqa: E402

T = FormType.parse


def fmt(x):
    if x is None:
        return "-"
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def table_2():
    print("Table 2: e_n(T), by Theorem 6.1 (checked against enumeration of Quad(V))")
    for n in range(1, 6):
        enum = stats.orbit_sizes(n)
        row = []
        for Ty in all_types(n):
            e = stats.orbit_size(n, Ty)
            assert e == enum[Ty]
            row.append(f"{Ty.name}={e}")
        print(f"  n = {n}: " + "  ".join(row))


def figure_1():
    print("\nFigure 1: p_8(T), the proportion of the 2^36 extension classes giving each group")
    for Ty in all_types(8):
        print(f"  {Ty.name:6} {Ty.group(8):24} {float(stats.proportion(8, Ty)):.4f}")


def table_3(max_n):
    print(f"\nTable 3: P_n^(k)(T), k = 0, ..., n (n <= {max_n}; rows equal to 1 omitted)")
    P5 = None
    for n in range(2, max_n + 1):
        P = [stats.prime_model_probabilities(n, k) for k in range(n + 1)]
        if n == 5:
            P5 = P
        for Ty in all_types(n):
            vals = [P[k][Ty] for k in range(n + 1)]
            if Ty.name == "III_0":
                assert vals == [stats.prime_model_III0(n, k) for k in range(n + 1)]
                continue
            if all(v == 1 for v in vals):
                continue
            print(f"  {Ty.name:6} n = {n}:  " + "  ".join(fmt(v) for v in vals))
    print("  III_0: 1 - (k+1)/2^n for every n and k (Theorem 6.5(1), checked)")
    if P5 is not None:
        II1 = T("II_1")
        worst = max(1 - P5[k][II1] for k in range(6))
        print(f"  Theorem 6.5(3): max_k 1 - P_5^(k)(II_1) = {fmt(worst)} < 2/5, "
              f"1 - P_5^(0)(II_1) = {fmt(1 - P5[0][II1])} < 1/24")
        assert worst < stats.Fraction(2, 5) and 1 - P5[0][II1] < stats.Fraction(1, 24)


def figure_2(samples):
    print(f"\nFigure 2: Monte Carlo estimates of P_n,t(T) ({samples} samples per point)")
    series = [(2, "III_0", range(2, 9)), (2, "I_1", range(2, 9)), (2, "II_1", range(2, 9)),
              (3, "I_1", range(3, 10)), (3, "III_1", range(3, 10))]
    for n, name, ts in series:
        Ty = T(name)
        est = [stats.more_primes_probability(n, t, Ty, samples=samples, seed=t) for t in ts]
        print(f"  n = {n}, {Ty.group(n):10} rate w_T/h = {fmt(stats.rate(n, Ty)):6} "
              + "  ".join(f"t={t}:{p:.3f}" for t, p in zip(ts, est)))
    bound = "  ".join(f"t={t}:{3 * (2 / 3) ** t / (1 - 3 * (1 / 3) ** t):.3f}" for t in range(2, 9))
    print(f"  bound for C4 x C2, 3(2/3)^t / (1 - 3(1/3)^t):  {bound}")


def table_4():
    print("\nTable 4: exponents e with N_n(X;T) ~ N_n(X)(log X)^-e")
    print("  n  type      w_T/h   proved >=  conjectured  proved <=")
    for n in range(1, 5):
        for Ty in all_types(n):
            if Ty.name == "I_0":
                continue
            lo, conj, hi = stats.discriminant_exponents(n, Ty)
            print(f"  {n}  {Ty.name:8} {fmt(stats.rate(n, Ty)):>7}   {fmt(lo):>8}  {fmt(conj):>11}  {fmt(hi):>9}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n5", action="store_true", help="include n = 5 in Table 3 (about 30 seconds)")
    ap.add_argument("--monte-carlo", nargs="?", type=int, const=20000, default=0, metavar="SAMPLES",
                    help="also estimate the points of Figure 2 (default 20000 samples per point)")
    args = ap.parse_args(argv)
    table_2()
    figure_1()
    table_3(5 if args.n5 else 4)
    if args.monte_carlo:
        figure_2(args.monte_carlo)
    table_4()


if __name__ == "__main__":
    main()
