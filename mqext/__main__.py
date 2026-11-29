"""Command line:  python -m mqext d_1 d_2 ... d_n [--explicit] [--verify]

Prints, for K = Q(sqrt d_1, ..., sqrt d_n), every type with generators
(Theorem 3.4) or minimal obstruction sets, and optionally explicit extensions.
"""

import argparse

from . import MultiquadraticField, admitted_types, all_types, explicit_extension, report
from .forms import FormType


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m mqext", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("d", nargs="+", type=int, help="the integers d_1, ..., d_n")
    ap.add_argument("--explicit", action="store_true",
                    help="also construct explicit extensions K(sqrt theta)")
    ap.add_argument("--verify", action="store_true",
                    help="check each explicit extension with PARI (needs cypari2)")
    args = ap.parse_args(argv)

    K = MultiquadraticField(args.d)
    print(report(K))
    if args.explicit or args.verify:
        print("\nExplicit extensions K(√θ):")
        adm = admitted_types(K, nicest=False)
        for T in all_types(K.n):
            if T == FormType("I", 0):
                continue
            if T not in adm:
                print(f"  {T.name:6} not admitted")
                continue
            r = explicit_extension(K, T)
            if r is None:
                print(f"  {T.name:6} none found")
                continue
            theta, q, used = r
            line = f"  {T.name:6} θ = {theta}   [{'; '.join(used)}]"
            if args.verify:
                from .verify import verify
                line += "   verified" if verify(theta, T) else "   VERIFICATION FAILED"
            print(line)


if __name__ == "__main__":
    main()
