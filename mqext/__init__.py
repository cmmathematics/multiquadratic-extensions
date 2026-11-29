"""Companion code for "Multiquadratic fields admitting central C2-extensions"."""
from .arith import INF, hilbert_symbol, legendre
from .forms import FormType, QuadForm, all_types
from .field import MultiquadraticField
from .criterion import (admitted_types, admits, check_generators, generators_from_form,
                        obstructions, report)
from .construct import (KElement, block_search, c4_block, charpoly, d8_block,
                        explicit_extension, witt_element)

__all__ = [
    "INF", "hilbert_symbol", "legendre", "FormType", "QuadForm", "all_types",
    "MultiquadraticField", "admitted_types", "admits", "check_generators",
    "generators_from_form", "obstructions", "report", "KElement", "block_search",
    "c4_block", "charpoly", "d8_block", "explicit_extension", "witt_element",
]
