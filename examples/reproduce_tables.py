"""Reproduce the tables of Section 4.2: generators or minimal obstruction sets
for the triquadratic fields, the three fields of degree 16 and the field of
degree 32.

    python examples/reproduce_tables.py
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from mqext import MultiquadraticField, report  # noqa: E402

TABLES = {
    "Triquadratic fields": [[2, 3, 5], [3, 7, 11], [5, 6, -7], [6, -11, -13],
                            [11, -17, 30], [-3, -5, -7]],
    "Degree 16": [[-1, 2, 3, 5], [10, -11, 13, 14], [-7, 10, 13, 34]],
    "Degree 32": [[2, -3, -5, 7, -13]],
}


def main():
    for title, fields in TABLES.items():
        print(f"=== {title} ===")
        for d in fields:
            print(report(MultiquadraticField(d)))
            print()


if __name__ == "__main__":
    main()
