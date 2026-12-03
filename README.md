# multiquadratic-extensions

Companion code for the paper **"Multiquadratic fields admitting central C₂-extensions"** (C. Middlebrook).

Let K = ℚ(√d₁, …, √dₙ) be a multiquadratic field of degree 2ⁿ. For each of the groups G that are central extensions of Gal(K/ℚ) ≅ C₂ⁿ by C₂, this code:

* **decides whether K admits a G-extension** (Theorems 3.3 and 3.4), by computing W_K = ker Φ_K and the types of the forms in it;
* gives **generators** a₁, b₁, …, a_m, b_m (, c) ∈ Δ_K satisfying Theorem 3.4 or, when there are none, the **minimal obstruction sets**: the smallest sets of places whose conditions cannot be met together;
* **constructs an explicit extension** K(√θ) from C₄-blocks, D₈-blocks and Witt's element (Lemma 4.2, equation (4), Proposition 4.3 and Table 1);
* **reproduces the computations** behind Sections 4–6: the examples of Section 4.2, the finite check in the proof of Theorem 5.2, Tables 2–4 and Figures 1–2; and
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

So ℚ(√3, √7, √11) admits D₈ × C₂, Q₈ × C₂ and D₈∘C₄, but not C₄ × C₂², because the conditions at 3, 7 and 11 cannot be met together. The last line is example (ii) of Section 4.2: no element of Δ_K is a sum of two squares, so there is no C₄-block, but the product of two overlapping D₈-blocks, (7 + 2√7)(6 + √3) = 42 + 7√3 + 12√7 + 2√3·√7, gives a D₈∘C₄-extension.

Add `--verify` to check each explicit extension with PARI (see below).

## Using it from Python

```python
from mqext import MultiquadraticField, FormType, admitted_types, obstructions, explicit_extension

K = MultiquadraticField([2, -3, -5, 7, -13])
K.places               # ['inf', 3, 5, 7, 13]   (this is S_K)

admitted_types(K)      # {type: generators} for every type K admits
obstructions(K)        # {type: [minimal obstruction sets]} for the others

T = FormType("II", 2)  # the group D8∘Q8 × C2
T.group(K.n)           # 'D8∘Q8 × C2'
theta, q, used = explicit_extension(K, T)
print(theta, q.type(), used)
```

The computations of Sections 5 and 6 are in `mqext.stats`:

```python
from mqext import FormType, stats

stats.orbit_size(5, FormType("III", 2))              # 13888: e_5(III_2), Theorem 6.1 and Table 2
stats.prime_model_probabilities(3, 0)                # P_3^(0)(T) for every type T, Table 3
stats.rate(3, FormType("III", 1))                    # 1/2: the rate w_T/h of Theorem 6.7
stats.discriminant_exponents(4, FormType("III", 1))  # (1, 7, 23/2): a row of Table 4
```

## Repository contents

| Path | Contents |
|---|---|
| `mqext/arith.py` | Factorisation, Legendre and Hilbert symbols (Lemma 3.1), sums of squares |
| `mqext/forms.py` | Quadratic forms on F₂ⁿ, their types I_m, II_m, III_m and groups (Theorems 2.4 and 2.6), and reduction to the normal forms (2) |
| `mqext/field.py` | Multiquadratic fields: the Kummer group Δ_K, the map λ, S_K, Φ_{K,v}, W_K, and the local data (9) used in Lemma 6.3 |
| `mqext/criterion.py` | Admitted types and generators (Theorems 3.3 and 3.4), an independent check of Theorem 3.4, minimal obstruction sets |
| `mqext/construct.py` | Exact arithmetic in K, C₄- and D₈-blocks, Witt's element, Proposition 4.3, and products of overlapping blocks |
| `mqext/stats.py` | Sections 5 and 6: orbit sizes (Theorem 6.1), W_K from local data (Lemma 6.3), the exact probabilities of Table 3, the check in the proof of Theorem 5.2, the Monte Carlo model of Figure 2 and the exponents of Table 4 |
| `mqext/verify.py` | Optional Galois-group check with PARI |
| `mqext/__main__.py` | The command line `python -m mqext d_1 ... d_n` |
| `examples/biquadratic.py` | Quadratic and biquadratic fields (Corollary 3.6, Table 1) |
| `examples/reproduce_section4.py` | The examples (ii)–(v) of Section 4.2 |
| `examples/reproduce_section5.py` | The finite check in the proof of Theorem 5.2 |
| `examples/reproduce_section6.py` | Tables 2–4 and Figures 1–2 |
| `tests/test_paper.py` | Checks of all of the above |

## Reproducing the paper

| In the paper | Command | Time |
|---|---|---|
| Corollary 3.6 and Table 1 | `python examples/biquadratic.py` | < 1 s |
| Section 4.2, examples (ii)–(v) | `python examples/reproduce_section4.py` | 5 s |
| Theorem 5.2, the check for m = 1, n = 3, t = 2 | `python examples/reproduce_section5.py` | < 1 s |
| Table 2 (Theorem 6.1), Figure 1 (Corollary 6.2), Table 3 for n ≤ 4, Table 4 | `python examples/reproduce_section6.py` | 1 s |
| Table 3 with n = 5, and the constants in the proof of Theorem 6.5(3) | `python examples/reproduce_section6.py --n5` | 30 s |
| Figure 2 (Theorem 6.7) | `python examples/reproduce_section6.py --monte-carlo` | 10 s |
| All checks | `python -m unittest discover tests` | 3 s (10 s with PARI) |

Set `MQEXT_SLOW=1` to include the n = 5 rows of Table 3 in the tests (about 30 seconds more). Figure 3 is not reproduced here: it needs a complete enumeration of multiquadratic fields by discriminant.

The tests check that

* the number of forms of each type agrees with Table 2 and with the formula of Theorem 6.1 for n ≤ 5, and the proportions of Figure 1 agree with Corollary 6.2;
* the examples (ii)–(v) of Section 4.2 hold: the overlapping blocks over ℚ(√3, √7, √11), that {∞} is never an obstruction set for n ≥ 3 (Proposition 3.8), the 6 of 8 and 15 of 16 combinations of types, with an example field for each, and the two fields of degree 16;
* all 256 fields in the proof of Theorem 5.2 admit a D₈ × C₂-extension;
* W_K computed from the local data of Lemma 6.3 agrees with W_K computed from Hilbert symbols, and the probabilities of Table 3 (Theorem 6.5), the Monte Carlo model of Figure 2 at t = n, and the exponents of Table 4 are as stated;
* further worked examples of generators and minimal obstruction sets for fields of degree 8, 16 and 32 still hold; and
* every explicit extension the code constructs for the test fields has the predicted Galois group (when PARI is available).

## Optional: checking Galois groups with PARI

```bash
pip install cypari2
python -m mqext 2 -3 -5 7 -13 --verify
```

For an explicit θ the code computes the minimal polynomial over ℚ of a primitive element √θ + β of K(√θ) and asks PARI for its Galois group. It then compares three invariants with those of the group of type T_m: the order 2ⁿ⁺¹, the order 2ⁿ⁻²ᵐ⁺¹ of the centre, and the number 2ⁿ − S(q) of elements of order 4. These determine the type (Lemma 2.2, Theorem 2.4), so this is an independent check of the construction.

## Conventions

* **Types and groups.** Types follow the normal forms (2): I_m is D₈^{∘m} × C₂^{n−2m}, II_m is D₈^{∘(m−1)}∘Q₈ × C₂^{n−2m}, and III_m is D₈^{∘m}∘C₄ × C₂^{n−2m−1}. The abelian group C₂ⁿ⁺¹ (type I_0) occurs over every K.
* **Generators** are printed as in Theorem 3.4: `(a1,b1;a2,b2)`, or `(a1,b1;c)` in type III. In type II the last pair is (a_m, b_m) of Theorem 3.4. Generators are not unique; the code picks ones with small entries.
* **Obstruction sets.** `×_{∞,5,7}` means that the conditions at ∞, 5 and 7 alone cannot be met simultaneously, while those at any proper subset can. There can be more than one minimal obstruction set, and all of them are listed.
* **Square roots.** Elements of K are written in the basis √d₁^{a₁}⋯√dₙ^{aₙ}, printed as products such as `√2·√(-3)`. Gal(K/ℚ) is identified with F₂ⁿ as in Section 4.1.
* **Places.** S_K consists of ∞ and the odd primes dividing d₁⋯dₙ. The place 2 is never needed, by Hilbert reciprocity (3).

## Limits

Deciding whether W_K contains a form of a given type enumerates W_K, and the obstruction sets and the computations in `mqext.stats` enumerate all 2^{n(n+1)/2} quadratic forms. This is instant for n ≤ 5 and feasible a little beyond. The explicit constructions are only sufficient: K can admit a group without the search finding a product of blocks for it.

## Citation

If you use this code, please cite the paper:

> C. Middlebrook, *Multiquadratic fields admitting central C₂-extensions*.

## License

MIT; see [LICENSE](LICENSE).
