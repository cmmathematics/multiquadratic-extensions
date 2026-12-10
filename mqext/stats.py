"""Counting and probabilities: the computations behind Sections 5 and 6 of the paper.

* :func:`orbit_sizes` and :func:`orbit_size`: the numbers e_n(T) of quadratic
  forms of each type, by enumeration and by the formula of Theorem 6.1
  (Table 2), and the proportions p_n(T) of Corollary 6.2 (Figure 1).
* :func:`local_rows`: W_K as the kernel of the local conditions of Lemma 6.3.
* :func:`prime_model_probabilities`: the exact probabilities P_n^{(k)}(T) for
  K = Q(sqrt(+-p_1), ..., sqrt(+-p_n)) (Section 6.1, Lemma 6.4, Table 3 and
  Theorem 6.5).
* :func:`theorem_5_2_check`: the finite check in the proof of Theorem 5.2 for
  m = 1, n = 3 and t = 2.
* :func:`more_primes_probability`: Monte Carlo estimates of P_{n,t}(T) in the
  model of Section 6.2 (Figure 2), and :func:`rate`, the rate w_T/h of
  Theorem 6.7.
* :func:`discriminant_exponents`: the exponents of Theorem 6.8 and
  Conjecture 6.9 (Table 4).

Quadratic forms are handled as coefficient vectors (see QuadForm.to_vector),
and a set of linear conditions on Quad(V) as a list of bit masks ("rows").
"""

import random
from fractions import Fraction
from functools import lru_cache
from itertools import product as _product

from .arith import legendre
from .criterion import admits
from .field import MultiquadraticField
from .forms import FormType, QuadForm, all_types, kernel, pair_list, rank_of


# ----------------------------------------------------------------------------
# Orbit sizes (Theorem 6.1, Corollary 6.2, Table 2, Figure 1)
# ----------------------------------------------------------------------------

@lru_cache(maxsize=None)
def type_table(n):
    """The type of every form in Quad(V), indexed by its coefficient vector.

    This enumerates all 2^{n(n+1)/2} forms, so it is meant for n <= 5."""
    N = len(pair_list(n))
    return tuple(QuadForm.from_vector(n, v).type() for v in range(1 << N))


def orbit_sizes(n):
    """e_n(T) for every type T, by enumerating Quad(V) (n <= 5)."""
    counts = {T: 0 for T in all_types(n)}
    for T in type_table(n):
        counts[T] += 1
    return counts


def alternating_count(n, r):
    """The number of alternating forms of rank r = 2m on F_2^n (Carlitz)."""
    m = r // 2
    num = 2 ** (m * (m - 1))
    for i in range(2 * m):
        num *= 2 ** (n - i) - 1
    den = 1
    for i in range(1, m + 1):
        den *= 2 ** (2 * i) - 1
    return num // den


def orbit_size(n, T):
    """e_n(T) by the formula of Theorem 6.1 (any n)."""
    m = T.m
    if T == FormType("I", 0):
        return 1
    a = alternating_count(n, 2 * m)
    if T.family == "I":
        return a * 2 ** (m - 1) * (2 ** m + 1)
    if T.family == "II":
        return a * 2 ** (m - 1) * (2 ** m - 1)
    return a * (2 ** n - 2 ** (2 * m))


def proportion(n, T):
    """p_n(T) = e_n(T) / 2^{n(n+1)/2} (Corollary 6.2; Figure 1 shows n = 8)."""
    return Fraction(orbit_size(n, T), 2 ** (n * (n + 1) // 2))


# ----------------------------------------------------------------------------
# W_K from local data (Lemma 6.3)
# ----------------------------------------------------------------------------

@lru_cache(maxsize=None)
def _q_at(n, u):
    """The linear functional q -> q(u) on coefficient vectors."""
    r = 0
    for k, (i, j) in enumerate(pair_list(n)):
        if (u >> i) & 1 and (u >> j) & 1:
            r |= 1 << k
    return r


@lru_cache(maxsize=None)
def _b_at(n, u, w):
    """The linear functional q -> b_q(u, w) on coefficient vectors."""
    r = 0
    for k, (i, j) in enumerate(pair_list(n)):
        if i != j and (((u >> i) & (w >> j)) ^ ((u >> j) & (w >> i))) & 1:
            r |= 1 << k
    return r


def local_rows(n, s, primes):
    """The linear conditions of Lemma 6.3, as rows; W_K is their kernel.

    ``s`` is the vector s_K of signs and ``primes`` a list of triples
    (chi_p, f_p, e_p) with e_p = (p - 1)/2 mod 2.  The condition at infinity
    is q(s_K) = 0, and the one at p is b_q(chi_p, f_p) + e_p q(chi_p) = 0."""
    rows = [_q_at(n, s)]
    for chi, f, e in primes:
        r = _b_at(n, chi, f)
        if e:
            r ^= _q_at(n, chi)
        rows.append(r)
    return rows


def field_rows(K):
    """The rows of Lemma 6.3 for a field K, computed from K.local_data().

    Their kernel is W_K; compare MultiquadraticField.phi_rows, which uses the
    Hilbert symbols (d_i, d_j)_v directly."""
    s, data = K.local_data()
    return local_rows(K.n, s, [(chi, f, (p - 1) // 2 % 2) for p, (chi, f) in data.items()])


def same_kernel(rows1, rows2):
    """True if two lists of rows define the same subspace of Quad(V)."""
    r = rank_of(rows1)
    return r == rank_of(rows2) == rank_of(list(rows1) + list(rows2))


def types_in_kernel(n, rows):
    """The set of types of the forms in the kernel of ``rows`` (n <= 5)."""
    table = type_table(n)
    span = [0]
    for b in kernel(rows, len(pair_list(n))):
        span += [x ^ b for x in span]
    return {table[v] for v in span}


# ----------------------------------------------------------------------------
# Square roots of primes (Section 6.1, Table 3, Theorem 6.5)
# ----------------------------------------------------------------------------

def _legendre_bit(L, e, a, k):
    """The bit b with (p_a/p_k) = (-1)^b, from the symbol data (quadratic reciprocity)."""
    return L[a, k] if a < k else L[k, a] ^ (e[a] & e[k])


def prime_model_rows(signs, e, L):
    """The rows of Lemma 6.3 for K = Q(sqrt(+-p_1), ..., sqrt(+-p_n)).

    ``signs[i]`` is 1 if d_i = -p_i, and the symbol data of Section 6.1 are
    ``e[k]`` with (-1/p_k) = (-1)^{e[k]} and ``L[j, k]`` (j < k) with
    (p_j/p_k) = (-1)^{L[j, k]}.  By Lemma 6.4 these determine W_K."""
    n = len(signs)
    s = sum(1 << i for i in range(n) if signs[i])
    primes = []
    for k in range(n):
        f = (1 << k) if (signs[k] and e[k]) else 0
        for i in range(n):
            if i != k and (signs[i] & e[k]) ^ _legendre_bit(L, e, i, k):
                f |= 1 << i
        primes.append((1 << k, f, e[k]))
    return local_rows(n, s, primes)


def prime_model_probabilities(n, k):
    """The exact probabilities P_n^{(k)}(T) of Section 6.1 for every type T.

    The first k of the n signs are negative (by Lemma 6.4 only k matters).
    This is the proportion of the 2^{n + n(n-1)/2} values of the symbol data
    for which W_K contains a form of type T.  Fast for n <= 4; n = 5 takes
    a few seconds for each k."""
    signs = [1] * k + [0] * (n - k)
    pairs = [(j, l) for j in range(n) for l in range(j + 1, n)]
    counts = {T: 0 for T in all_types(n)}
    total = 0
    for e in _product((0, 1), repeat=n):
        for bits in _product((0, 1), repeat=len(pairs)):
            for T in types_in_kernel(n, prime_model_rows(signs, e, dict(zip(pairs, bits)))):
                counts[T] += 1
            total += 1
    return {T: Fraction(c, total) for T, c in counts.items()}


def prime_model_III0(n, k):
    """P_n^{(k)}(III_0) = 1 - (k+1)/2^n (Theorem 6.5(1))."""
    return 1 - Fraction(k + 1, 2 ** n)


# ----------------------------------------------------------------------------
# The finite check in the proof of Theorem 5.2 (m = 1, n = 3, t = 2)
# ----------------------------------------------------------------------------

def _odd_primes(bound):
    return [p for p in range(3, bound) if all(p % r for r in range(2, int(p ** 0.5) + 1))]


def theorem_5_2_check(prime_bound=200):
    """Check the last step of the proof of Theorem 5.2(1).

    For n = 3 and exactly two odd ramified primes p, q, with -1 not in
    Delta_K, the group Delta_K is one of the 8 hyperplanes of <-1, 2, p, q>
    not containing -1, and the relevant Hilbert symbols depend only on p and
    q modulo 8 and on (q/p).  For one pair (p, q) realising each of these
    4 * 4 * 2 possibilities and each hyperplane, check that K admits a
    G-extension of type I_1.

    Returns ``(cases, failures)``: the number of fields checked and a list of
    the fields (as generator lists) that fail.  The claim is that there are
    32 * 8 = 256 cases and no failures."""
    reps = {}
    primes = _odd_primes(prime_bound)
    for p in primes:
        for q in primes:
            if p != q:
                reps.setdefault((p % 8, q % 8, legendre(q, p)), (p, q))
    if len(reps) != 32:
        raise ValueError("prime_bound too small to realise all 32 cases")
    I1 = FormType("I", 1)
    cases, failures = 0, []
    for p, q in reps.values():
        gens = [-1, 2, p, q]
        for x, y, z in _product((0, 1), repeat=3):
            f = (1, x, y, z)  # the hyperplane f = 0; f(-1) = 1, so -1 is not in it
            H = [v for v in range(1, 16) if sum(f[i] * ((v >> i) & 1) for i in range(4)) % 2 == 0]
            basis = []
            for v in H:
                if rank_of(basis + [v]) > len(basis):
                    basis.append(v)
            d = []
            for v in basis:
                x_ = 1
                for i in range(4):
                    if (v >> i) & 1:
                        x_ *= gens[i]
                d.append(x_)
            cases += 1
            if not admits(MultiquadraticField(d), I1):
                failures.append(d)
    return cases, failures


# ----------------------------------------------------------------------------
# More ramified primes (Section 6.2, Theorem 6.7, Figure 2)
# ----------------------------------------------------------------------------

def w(n, T):
    """w_T from equation (10) (for T = I_0 this is h = 2^n - 1)."""
    e = n - 2 * T.m - (2 if T.family == "III" else 1)
    return Fraction(2 ** (n - 1)) + Fraction(2) ** e - 1


def rate(n, T):
    """The rate w_T/h of Theorem 6.7: P_{n,t}(T)^{1/t} -> w_T/h as t -> oo."""
    return w(n, T) / (2 ** n - 1)


def more_primes_rows(n, t, rng):
    """The rows of Lemma 6.3 for one random field in the model of Section 6.2:
    labels uniform on V - {0} conditioned on spanning V, and uniform symbol data."""
    h = 2 ** n - 1
    while True:
        labels = [rng.randrange(1, h + 1) for _ in range(t)]
        if rank_of(labels) == n:
            break
    e = [rng.randrange(2) for _ in range(t)]
    L = {(a, b): rng.randrange(2) for a in range(t) for b in range(a + 1, t)}
    primes = []
    for k in range(t):
        f = 0
        for a in range(t):
            if a != k and _legendre_bit(L, e, a, k):
                f ^= labels[a]
        primes.append((labels[k], f, e[k]))
    return local_rows(n, 0, primes)  # K is real, so s_K = 0


def more_primes_probability(n, t, T, samples=10000, seed=0):
    """A Monte Carlo estimate of P_{n,t}(T) (Figure 2 uses 40000 or 20000 samples)."""
    rng = random.Random(seed)
    hits = sum(T in types_in_kernel(n, more_primes_rows(n, t, rng)) for _ in range(samples))
    return hits / samples


def more_primes_bounds(n, t, T):
    """The lower and upper bounds of Theorem 6.7 for P_{n,t}(T), as floats
    (the upper bound is None when pi_t <= 0)."""
    h = 2 ** n - 1
    wT = float(w(n, T))
    pi_t = 1 - h * ((2 ** (n - 1) - 1) / h) ** t
    lower = 0.5 * (1 - h * (1 - 1 / (2 * wT)) ** t) * (wT / h) ** t
    upper = 4 ** h * orbit_size(n, T) / pi_t * (wT / h) ** t if pi_t > 0 else None
    return lower, upper


# ----------------------------------------------------------------------------
# Ordering by discriminant (Theorem 6.8, Conjecture 6.9, Table 4)
# ----------------------------------------------------------------------------

def discriminant_exponents(n, T):
    """Exponents e with N_n(X;T) ~ N_n(X) (log X)^{-e} (Table 4).

    Returns ``(lower, conjectured, upper)``: the lower bound 2^{n-2m-2} from
    Theorem 6.8(1) (type III only, otherwise None), the value h - w_T
    predicted by Conjecture 6.9, and the upper bound beta from Theorem 6.8(2)."""
    m, h = T.m, 2 ** n - 1
    two = Fraction(2)
    if T.family == "III":
        lower = two ** (n - 2 * m - 2)
        beta = 2 ** n - 3 ** (m + 1) * two ** (n - 3 * m - 2)
    else:
        lower = None
        beta = 2 ** n - 3 ** m * two ** (n - 3 * m)
    return lower, h - w(n, T), beta
