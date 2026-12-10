"""Quadratic and biquadratic fields: the classical cases (Corollary 3.6, Table 1).

For each field, print which of C_4, D_8, Q_8 (and C_4 x C_2) occur, with
generators, and an explicit element theta such that K(sqrt theta) is the
extension.  With cypari2 installed, the Galois group of each K(sqrt theta)
is checked as well.

    python examples/classical_cases.py
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from mqext import MultiquadraticField, admitted_types, all_types, explicit_extension  # noqa: E402
from mqext.criterion import format_generators  # noqa: E402
from mqext.forms import FormType  # noqa: E402

try:
    from mqext.verify import verify
    import cypari2  # noqa: F401
    HAVE_PARI = True
except ImportError:
    HAVE_PARI = False

FIELDS = [[5], [-2], [65], [2, 3], [-1, 5], [3, 7], [5, 6], [-1, -2], [2, 5], [7, 11]]


def main():
    for d in FIELDS:
        K = MultiquadraticField(d)
        adm = admitted_types(K)
        print(K)
        for T in all_types(K.n):
            if T == FormType("I", 0):
                continue
            G = T.group(K.n)
            if T not in adm:
                print(f"  {G:10} not admitted")
                continue
            r = explicit_extension(K, T)
            theta = f"θ = {r[0]}" if r else "(no explicit θ found)"
            check = ""
            if r and HAVE_PARI:
                check = "  [Galois group checked]" if verify(r[0], T) else "  [CHECK FAILED]"
            print(f"  {G:10} generators {format_generators(T, adm[T]):12} {theta}{check}")
        print()


if __name__ == "__main__":
    main()
