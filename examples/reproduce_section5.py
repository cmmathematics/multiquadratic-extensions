"""Reproduce the finite check in the proof of Theorem 5.2(1).

For m = 1, n = 3 and t = 2 odd ramified primes p, q with -1 not in Delta_K,
the group Delta_K is one of the 8 hyperplanes of <-1, 2, p, q> not containing
-1, and the Hilbert symbols that matter depend only on p and q modulo 8 and on
(q/p).  For one pair (p, q) in each of the 4 * 4 * 2 cases and each of the 8
hyperplanes, this checks that K admits a G-extension of type I_1 (D8 x C2).

    python examples/reproduce_section5.py
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from mqext.stats import theorem_5_2_check  # noqa: E402


def main():
    cases, failures = theorem_5_2_check()
    print(f"Theorem 5.2, m = 1, n = 3, t = 2: checked {cases} fields "
          f"(32 residue cases x 8 hyperplanes)")
    if failures:
        print("FAILED for:", failures)
        return False
    print("Every one admits a D8 x C2-extension.")
    return True


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
