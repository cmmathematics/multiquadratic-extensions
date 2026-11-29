# multiquadratic-extensions

Companion code for the paper **"Multiquadratic fields admitting central C₂-extensions"** (C. Middlebrook).

Let K = ℚ(√d₁, …, √dₙ) be a multiquadratic field of degree 2ⁿ. For each of the groups G that are central extensions of Gal(K/ℚ) ≅ C₂ⁿ by C₂, this code:

* **decides whether K admits a G-extension** (Theorems 3.3 and 3.4), by computing W_K = ker Φ_K and the types of the forms in it;
* gives **generators** a₁, b₁, …, a_m, b_m (, c) ∈ Δ_K satisfying Theorem 3.4, or the **minimal obstruction sets** S ⊆ S_K (the entries ×_S in the tables of Section 4.2);
* **constructs an explicit extension** K(√θ) from C₄-blocks, D₈-blocks and Witt's element (Lemma 4.2, equation (5), Proposition 4.3 and Table 2), and
* optionally **checks the Galois group** of K(√θ) with PARI/GP.

The code is plain Python 3 (3.8 or later) with no required dependencies.

## Quick start

```bash
git clone https://github.com/cmmathematics/multiquadratic-extensions.git
cd multiquadratic-extensions
python -m mqext 3 7 11 --explicit
```

```
K = Q(√3, √7, √11),  S_K = {∞, 3, 7, 11}
  I_1    D8 × C2                (7,21)
  II_1   Q8 × C2                (21,77)
  III_0  C4 × C2^2              ×_{3,7,11}
  III_1  D8∘C4                  (3,231;7)

Explicit extensions K(√θ):
  I_1    θ = 7 + 2√7   [D8-block for (7,21)]
  II_1   θ = 1 - 4/21√3·√7 + 5/33√3·√11 - 8/77√7·√11   [Witt element for (21,33)]
  III_0  not admitted
  III_1  θ = 42 + 7√3 + 12√7 + 2√3·√7   [D8-block for (7,21); D8-block for (3,33)]
```

So ℚ(√3, √7, √11) admits D₈ × C₂, Q₈ × C₂ and D₈∘C₄, but not C₄ × C₂², because the conditions at 3, 7 and 11 cannot be met together. The last line is the extension of the example over ℚ(√3, √7, √11) in Section 4.2: (7 + 2√7)(6 + √3) = 42 + 7√3 + 12√7 + 2√3·√7.

Add `--verify` to check each explicit extension with PARI (see below).

## Using it from Python

```python
from mqext import MultiquadraticField, FormType, admitted_types, obstructions, explicit_extension

K = MultiquadraticField([2, -3, -5, 7, -13])
K.places                      # ['inf', 3, 5, 7, 13]  (this is S_K)

admitted_types(K)             # {type: generators} for every type K admits
obstructions(K)               # {type: [minimal obstruction sets]} for the others

T = FormType("II", 2)         # the group D8∘Q8 × C2
T.group(K.n)                  # 'D8∘Q8 × C2'
theta, q, used = explicit_extension(K, T)
print(theta, q.type(), used)
```

## Repository contents

| Path | Contents |
|---|---|
| `mqext/arith.py` | Factorisation, Legendre and Hilbert symbols (Lemma 3.1), sums of squares |
| `mqext/forms.py` | Quadratic forms on F₂ⁿ, their types I_m, II_m, III_m, and reduction to the normal forms (3) |
| `mqext/field.py` | Multiquadratic fields: the Kummer group Δ_K, the map λ, S_K, Φ_{K,v}, W_K and the local data of Lemma 6.1 |
| `mqext/criterion.py` | Admitted types and generators (Theorems 3.3, 3.4), an independent check of Theorem 3.4, obstruction sets |
| `mqext/construct.py` | Exact arithmetic in K, C₄- and D₈-blocks, Witt's element, Proposition 4.3, and products of blocks |
| `mqext/verify.py` | Optional Galois-group check with PARI |
| `examples/biquadratic.py` | The quadratic and biquadratic cases (Corollary 3.6, Table 2) |
| `examples/reproduce_tables.py` | Reproduces the tables of Section 4.2 for n = 3, 4, 5 |
| `tests/test_paper.py` | Checks against Table 1, the tables of Section 4.2 and the explicit extensions |

## Reproducing the paper

```bash
python examples/biquadratic.py          # quadratic and biquadratic fields
python examples/reproduce_tables.py     # the tables of Section 4.2
python -m unittest discover tests       # all checks (about 10 seconds)
```

The tests check that

* the number of forms of each type agrees with Table 1 (Theorem 2.7) for n ≤ 5;
* every generator in the tables of Section 4.2 satisfies Theorem 3.4, and every obstruction set listed there is a minimal obstruction set;
* every explicit extension in Section 4.2, and every extension the code constructs for the test fields, has the predicted Galois group (when PARI is available).

## Optional: checking Galois groups with PARI

```bash
pip install cypari2
python -m mqext 2 -3 -5 7 -13 --verify
```

For an explicit θ the code computes the minimal polynomial over ℚ of a primitive element √θ + β of K(√θ) and asks PARI for its Galois group. It then compares three invariants with those of the group of type T_m: the order 2ⁿ⁺¹, the order 2ⁿ⁻²ᵐ⁺¹ of the centre, and the number 2ⁿ − S(q) of elements of order 4. These determine the type (Lemma 2.2, Theorem 2.4), so this is an independent check of the construction.

## Conventions

* **Types and groups.** Types follow the normal forms (3): I_m is D₈^{∘m} × C₂^{n−2m}, II_m is D₈^{∘(m−1)}∘Q₈ × C₂^{n−2m}, and III_m is D₈^{∘m}∘C₄ × C₂^{n−2m−1}. The abelian group C₂ⁿ⁺¹ (type I_0) occurs over every K.
* **Generators** are printed as in the paper: `(a1,b1;a2,b2)`, or `(a1,b1;c)` in type III. In type II the last pair is (a_m, b_m) of Theorem 3.4. Generators are not unique; the code picks ones with small entries.
* **Obstruction sets.** `×_{∞,5,7}` means that the conditions at ∞, 5 and 7 alone cannot be met simultaneously, while those at any proper subset can. There can be more than one minimal obstruction set, and all of them are listed.
* **Square roots.** Elements of K are written in the basis √d₁^{a₁}⋯√dₙ^{aₙ}, printed as products such as `√2·√(-3)`. Gal(K/ℚ) is identified with F₂ⁿ as in Section 4.1.
* **Places.** S_K consists of ∞ and the odd primes dividing d₁⋯dₙ. The place 2 is never needed, by Hilbert reciprocity (4).

## Limits

Deciding whether W_K contains a form of a given type enumerates W_K, and the obstruction sets enumerate all 2^{n(n+1)/2} quadratic forms. This is instant for n ≤ 5 and feasible a little beyond. The explicit constructions are only sufficient: K can admit a group without the search finding a product of blocks for it.

## Citation

If you use this code, please cite the paper:

> C. Middlebrook, *Multiquadratic fields admitting central C₂-extensions*.

## License

MIT; see [LICENSE](LICENSE).
