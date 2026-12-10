"""Explicit G-extensions K(sqrt(theta)) (Section 4.1 and Table 1 of the paper).

Elements of K are stored exactly, with rational coefficients, in the basis

    e_a = prod_i sqrt(d_i)^{a_i},     a in F_2^n,

so that e_a e_b = (prod_{i in a and b} d_i) e_{a xor b}.  For a squarefree
delta in Delta_K we write sqrt(delta) for e_a with a the coordinates of delta.
(For a single generator this is the usual square root; for products it can
differ from the "principal" square root by a sign, which does not matter for
any of the constructions below.)

The Galois group Gal(K/Q) is identified with V = F_2^n: sigma acts by
sigma(e_a) = (-1)^{<sigma, a>} e_a, so that l_delta(sigma) = 1 exactly when
sigma(sqrt delta) = -sqrt delta, as in Section 4.1.
"""

from fractions import Fraction
from itertools import combinations

from .arith import hilbert_symbol, is_sum_of_two_squares, solve_legendre, \
    sums_of_three_squares, two_squares
from .forms import FormType, QuadForm, parity, rank_of


class KElement:
    """An element sum_a c_a e_a of K with rational coefficients."""

    __slots__ = ("K", "c")

    def __init__(self, K, coeffs=None):
        self.K = K
        self.c = {a: Fraction(x) for a, x in (coeffs or {}).items() if x}

    @classmethod
    def rational(cls, K, x):
        return cls(K, {0: x})

    @classmethod
    def sqrt(cls, K, delta):
        """sqrt(delta) = e_a for delta in Delta_K."""
        return cls(K, {K.coords(delta): 1})

    @classmethod
    def from_terms(cls, K, terms):
        """From ``{delta: coefficient}``, meaning sum coefficient * sqrt(delta);
        use delta = 1 for the rational part.  Example: ``{1: 2, 2: 1}`` is 2 + sqrt 2."""
        out = cls(K)
        for delta, x in terms.items():
            out = out + cls(K, {K.coords(delta): x})
        return out

    def __add__(self, other):
        if not isinstance(other, KElement):
            other = KElement.rational(self.K, other)
        c = dict(self.c)
        for a, x in other.c.items():
            c[a] = c.get(a, 0) + x
        return KElement(self.K, c)

    __radd__ = __add__

    def __neg__(self):
        return KElement(self.K, {a: -x for a, x in self.c.items()})

    def __sub__(self, other):
        return self + (-other if isinstance(other, KElement) else -Fraction(other))

    def __mul__(self, other):
        if not isinstance(other, KElement):
            return KElement(self.K, {a: x * other for a, x in self.c.items()})
        d = self.K.d
        c = {}
        for a, x in self.c.items():
            for b, y in other.c.items():
                both = a & b
                f = 1
                i = 0
                while both:
                    if both & 1:
                        f *= d[i]
                    both >>= 1
                    i += 1
                k = a ^ b
                c[k] = c.get(k, 0) + x * y * f
        return KElement(self.K, c)

    __rmul__ = __mul__

    def conj(self, sigma):
        """sigma(self) for sigma in V = Gal(K/Q)."""
        return KElement(self.K, {a: (-x if parity(a & sigma) else x) for a, x in self.c.items()})

    def is_zero(self):
        return not self.c

    def is_rational(self):
        return all(a == 0 for a in self.c)

    def denominator(self):
        from math import lcm
        out = 1
        for x in self.c.values():
            out = lcm(out, x.denominator)
        return out

    def __eq__(self, other):
        return isinstance(other, KElement) and self.c == other.c

    def __str__(self):
        if not self.c:
            return "0"
        parts = []
        for a in sorted(self.c, key=lambda a: (bin(a).count("1"), a)):
            x = self.c[a]
            mag = abs(x)
            if a == 0:
                term = str(mag)
            else:
                root = "·".join(f"√{d}" if d > 0 else f"√({d})"
                                for i, d in enumerate(self.K.d) if (a >> i) & 1)
                term = root if mag == 1 else f"{mag}{root}"
            parts.append(("-" if x < 0 else "+", term))
        s = ("-" if parts[0][0] == "-" else "") + parts[0][1]
        for sign, term in parts[1:]:
            s += f" {sign} {term}"
        return s

    __repr__ = __str__


def product(elements):
    out = None
    for x in elements:
        out = x if out is None else out * x
    return out


# ----------------------------------------------------------------------------
# Blocks (Lemma 4.2 and Witt's element (4))
# ----------------------------------------------------------------------------

def linear_form(K, delta):
    """l_delta as a QuadForm."""
    return QuadForm.linear(K.n, K.coords(delta))


def c4_block(K, c):
    """C_4-block: for c = s^2 + t^2 in Delta_K, theta = c + s sqrt(c), q_theta = l_c."""
    st = two_squares(c)
    if st is None or c == 1:
        raise ValueError(f"{c} is not a sum of two squares (other than 1)")
    s, _ = st
    theta = KElement.from_terms(K, {1: c, c: s})
    return theta, linear_form(K, c)


def splits(a, b, places):
    return all(hilbert_symbol(a, b, v) == 1 for v in places)


def d8_block(K, a, b, bound=200):
    """D_8-block: if (a, b) splits, theta = z + x sqrt(a) with z^2 - a x^2 = b y^2;
    then q_theta = l_a l_b (Lemma 4.2)."""
    if not splits(a, b, K.places):
        raise ValueError(f"the pair ({a}, {b}) does not split")
    sol = solve_legendre(a, b, bound)
    if sol is None:
        raise ValueError(f"no solution of z^2 = {a}x^2 + {b}y^2 with |x|, y <= {bound}")
    x, y, z = sol
    theta = KElement.from_terms(K, {1: z, a: x})
    q = QuadForm.product(K.n, K.coords(a), K.coords(b))
    return theta, q


def witt_matrices(a, b, bound=8):
    """Yield rational 3x3 matrices P with P^T P = diag(a, b, ab) and det P = ab,
    as lists of columns.  Columns p_1, p_2 are searched among vectors
    (x, y, z)/r with x^2 + y^2 + z^2 = a r^2, resp. b r^2, r <= bound, and
    p_3 = p_1 x p_2, which automatically has norm ab and gives det P = ab."""
    for r1 in range(1, bound + 1):
        V1 = sums_of_three_squares(a * r1 * r1)
        if not V1:
            continue
        for r2 in range(1, bound + 1):
            V2 = sums_of_three_squares(b * r2 * r2)
            for p in V1:
                for q in V2:
                    if p[0] * q[0] + p[1] * q[1] + p[2] * q[2] == 0:
                        p1 = [Fraction(x, r1) for x in p]
                        p2 = [Fraction(x, r2) for x in q]
                        p3 = [p1[1] * p2[2] - p1[2] * p2[1],
                              p1[2] * p2[0] - p1[0] * p2[2],
                              p1[0] * p2[1] - p1[1] * p2[0]]
                        yield [p1, p2, p3]


def witt_element(K, a, b, bound=8):
    """Witt's element (4) for positive independent a, b with (-a,-b)_p = 1 for all
    odd p:  theta = 1 + p11/a sqrt a + p22/b sqrt b + p33/(ab) sqrt a sqrt b,
    with q_theta = l_a + l_b + l_a l_b (type II_1)."""
    if not (a > 0 and b > 0):
        raise ValueError("Witt's element needs a, b > 0")
    if not all(hilbert_symbol(-a, -b, p) == 1 for p in K.odd_primes):
        raise ValueError(f"(-{a}, -{b})_p = -1 for some odd p")
    sa, sb = KElement.sqrt(K, a), KElement.sqrt(K, b)
    for p1, p2, p3 in witt_matrices(a, b, bound):
        theta = 1 + sa * (p1[0] / a) + sb * (p2[1] / b) + (sa * sb) * (p3[2] / (a * b))
        if not theta.is_zero():
            break
    else:
        raise ValueError(f"no suitable matrix P found with denominators <= {bound}")
    ca, cb = K.coords(a), K.coords(b)
    q = QuadForm.linear(K.n, ca) + QuadForm.linear(K.n, cb) + QuadForm.product(K.n, ca, cb)
    return theta, q


# ----------------------------------------------------------------------------
# Proposition 4.3
# ----------------------------------------------------------------------------

def _split_pairs(K):
    els = [(K.element(a), a) for a in range(1, 1 << K.n)]
    out = []
    for (x, ax), (y, ay) in combinations(els, 2):
        if rank_of([ax, ay]) == 2 and splits(x, y, K.places):
            out.append((x, y))
    out.sort(key=lambda p: (max(abs(p[0]), abs(p[1])), abs(p[0]) + abs(p[1])))
    return out


def _witt_pairs(K):
    els = [K.element(a) for a in range(1, 1 << K.n) if K.element(a) > 0]
    out = []
    for x, y in combinations(els, 2):
        if rank_of([K.coords(x), K.coords(y)]) == 2 and \
                all(hilbert_symbol(-x, -y, p) == 1 for p in K.odd_primes):
            out.append((x, y))
    out.sort(key=lambda p: (max(p), sum(p)))
    return out


def explicit_extension(K, T, bound=200):
    """Search for an explicit G-extension K(sqrt(theta)) of type T using
    Proposition 4.3: products of D_8-blocks, times a C_4-block (type III) or
    Witt's element (type II).

    If Proposition 4.3 gives nothing, falls back to :func:`block_search`
    (products of up to three blocks with overlapping forms, as in the example
    over Q(sqrt 3, sqrt 7, sqrt 11) in Section 4.2(ii)).

    Returns ``(theta, q_theta, blocks used)``, or None if nothing is found.
    Both methods are only sufficient: K can admit T without such a product.
    """
    n = K.n
    if not T.exists_for(n):
        raise ValueError(f"type {T} does not exist for n = {n}")
    if T == FormType("I", 0):
        return None
    pairs = _split_pairs(K)
    k = T.m - (1 if T.family == "II" else 0)
    extras = [None]
    if T.family == "III":
        extras = [c for c in (K.element(a) for a in range(1, 1 << n))
                  if c > 0 and is_sum_of_two_squares(c)]
        extras.sort(key=abs)
    elif T.family == "II":
        extras = _witt_pairs(K)
    for extra in extras:
        for chosen in combinations(pairs, k):
            gens = [g for p in chosen for g in p]
            if T.family == "II":
                gens += list(extra)
            elif T.family == "III":
                gens += [extra]
            if rank_of([K.coords(g) for g in gens]) != len(gens):
                continue
            try:
                parts = [d8_block(K, a, b, bound) for a, b in chosen]
                if T.family == "III":
                    parts.append(c4_block(K, extra))
                elif T.family == "II":
                    parts.append(witt_element(K, *extra))
            except ValueError:
                continue
            theta = product(t for t, _ in parts)
            q = QuadForm.zero(n)
            for _, f in parts:
                q = q + f
            assert q.type() == T
            used = [f"D8-block for ({a},{b})" for a, b in chosen]
            if T.family == "III":
                used.append(f"C4-block for {extra}")
            elif T.family == "II":
                used.append(f"Witt element for ({extra[0]},{extra[1]})")
            return theta, q, tuple(used)
    return block_search(K, T, bound=bound)


def available_blocks(K, bound=200):
    """All blocks of K: (description, form, maker) for every C_4-block, every
    D_8-block of a split pair and every Witt element (Lemma 4.2, equation (4))."""
    out = []
    n = K.n
    for a in range(1, 1 << n):
        c = K.element(a)
        if c > 0 and is_sum_of_two_squares(c):
            out.append((f"C4-block for {c}", linear_form(K, c), (c4_block, (K, c))))
    for a, b in _split_pairs(K):
        out.append((f"D8-block for ({a},{b})",
                    QuadForm.product(n, K.coords(a), K.coords(b)), (d8_block, (K, a, b, bound))))
    for a, b in _witt_pairs(K):
        ca, cb = K.coords(a), K.coords(b)
        f = QuadForm.linear(n, ca) + QuadForm.linear(n, cb) + QuadForm.product(n, ca, cb)
        out.append((f"Witt element for ({a},{b})", f, (witt_element, (K, a, b))))
    return out


def block_search(K, T, max_blocks=3, bound=200):
    """Search products of at most ``max_blocks`` blocks whose form q_theta (the
    sum of the block forms, Lemma 4.1) has type T, as in the example over
    Q(sqrt 3, sqrt 7, sqrt 11) in Section 4.2(ii).

    Returns ``(theta, q_theta, blocks used)`` or None."""
    blocks = available_blocks(K, bound)
    seen = {}
    for b in blocks:  # keep one block per form
        seen.setdefault(b[1], b)
    blocks = list(seen.values())
    for k in range(1, max_blocks + 1):
        for combo in combinations(blocks, k):
            q = QuadForm.zero(K.n)
            for _, f, _ in combo:
                q = q + f
            if q.is_zero() or q.type() != T:
                continue
            try:
                thetas = [maker(*args)[0] for _, _, (maker, args) in combo]
            except ValueError:
                continue
            return product(thetas), q, tuple(d for d, _, _ in combo)
    return None


# ----------------------------------------------------------------------------
# A primitive element of K(sqrt theta) and its minimal polynomial
# ----------------------------------------------------------------------------

def _poly_mul(f, g):
    out = [None] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            t = x * y
            out[i + j] = t if out[i + j] is None else out[i + j] + t
    return out


def charpoly(theta, beta=None):
    """The characteristic polynomial over Q of alpha = sqrt(theta) + beta,
    for beta in K (default: sum_i (i+1) sqrt(d_i)).

    Returns integer coefficients, constant term first, when theta and beta
    are integral.  It is prod_sigma ((X - sigma beta)^2 - sigma theta).
    """
    K = theta.K
    if beta is None:
        beta = KElement(K, {1 << i: i + 1 for i in range(K.n)})
    one = KElement.rational(K, 1)
    # f(X) = X^2 - 2 beta X + beta^2 - theta, coefficients constant term first
    f = [beta * beta - theta, beta * (-2), one]
    for i in range(K.n):
        sigma = 1 << i
        f = _poly_mul(f, [c.conj(sigma) for c in f])
    coeffs = []
    for c in f:
        if not c.is_rational():
            raise ArithmeticError("characteristic polynomial is not rational")
        x = c.c.get(0, Fraction(0))
        coeffs.append(x)
    return coeffs


def integral_theta(theta):
    """Multiply theta by a square so that all coefficients are integers
    (this does not change the field K(sqrt theta) or q_theta)."""
    den = theta.denominator()
    return theta * (den * den)
