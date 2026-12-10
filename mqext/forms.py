"""Quadratic forms on V = F_2^n and their classification (Section 2 of the paper).

Vectors of V are stored as integers used as bit masks: bit ``i`` is the i-th
coordinate.  Linear forms on V are stored the same way: the mask ``a``
stands for the linear form ``sum_i a_i x_i``.

A quadratic form is ``q = sum_{i <= j} c_ij x_i x_j`` with ``x_i^2 = x_i``
as functions, stored as upper-triangular rows: ``rows[i]`` has bit ``j`` set
exactly when ``c_ij = 1`` (so ``j >= i``).
"""

from dataclasses import dataclass


def parity(x):
    return bin(x).count("1") & 1


# ----------------------------------------------------------------------------
# Types and groups
# ----------------------------------------------------------------------------

@dataclass(frozen=True, order=True)
class FormType:
    """One of the types I_m, II_m, III_m of the normal forms (2) in the paper."""

    family: str  # "I", "II" or "III"
    m: int

    def __post_init__(self):
        if self.family not in ("I", "II", "III"):
            raise ValueError("family must be 'I', 'II' or 'III'")
        if self.m < 0 or (self.family == "II" and self.m < 1):
            raise ValueError("invalid m for this family")

    @property
    def name(self):
        return f"{self.family}_{self.m}"

    @property
    def t(self):
        """Number of generators in Theorem 3.4: 2m, or 2m+1 in type III."""
        return 2 * self.m + (1 if self.family == "III" else 0)

    def exists_for(self, n):
        return self.t <= n

    def group(self, n):
        """The group of this type for [K:Q] = 2^n (Theorem 2.6)."""
        if not self.exists_for(n):
            raise ValueError(f"type {self.name} does not exist for n = {n}")
        parts = []
        if self.family == "I":
            parts += ["D8"] * self.m
        elif self.family == "II":
            parts += ["D8"] * (self.m - 1) + ["Q8"]
        else:
            parts += ["D8"] * self.m + ["C4"]
        k = n - self.t  # number of extra C2 factors
        if not parts:
            return f"C2^{k + 1}" if k + 1 > 1 else "C2"
        s = "∘".join(parts)
        if k == 1:
            s += " × C2"
        elif k > 1:
            s += f" × C2^{k}"
        return s

    def __str__(self):
        return self.name

    @classmethod
    def parse(cls, s):
        fam, m = s.strip().split("_")
        return cls(fam, int(m))


def all_types(n):
    """All types that occur for n, in the order I_0..I_k, II_1..II_k, III_0..."""
    out = [FormType("I", m) for m in range(n // 2 + 1)]
    out += [FormType("II", m) for m in range(1, n // 2 + 1)]
    out += [FormType("III", m) for m in range((n - 1) // 2 + 1)]
    return out


# ----------------------------------------------------------------------------
# Quadratic forms
# ----------------------------------------------------------------------------

class QuadForm:
    """A quadratic form on F_2^n."""

    __slots__ = ("n", "rows")

    def __init__(self, n, rows=None):
        self.n = n
        if rows is None:
            rows = [0] * n
        rows = list(rows)
        if len(rows) != n:
            raise ValueError("need one row per coordinate")
        for i, r in enumerate(rows):
            if r & ((1 << i) - 1):
                raise ValueError("rows must be upper triangular")
        self.rows = tuple(rows)

    # --- construction -------------------------------------------------------

    @classmethod
    def zero(cls, n):
        return cls(n)

    @classmethod
    def from_coefficients(cls, n, coeffs):
        """From an iterable of index pairs (i, j), 0-based: q = sum x_i x_j."""
        rows = [0] * n
        for i, j in coeffs:
            i, j = min(i, j), max(i, j)
            rows[i] ^= 1 << j
        return cls(n, rows)

    @classmethod
    def linear(cls, n, a):
        """The linear form sum a_i x_i, viewed as a quadratic form."""
        return cls(n, [(1 << i) if (a >> i) & 1 else 0 for i in range(n)])

    @classmethod
    def product(cls, n, a, b):
        """The product of linear forms (sum a_i x_i)(sum b_j x_j), using x_i^2 = x_i."""
        rows = [0] * n
        for i in range(n):
            for j in range(n):
                if (a >> i) & 1 and (b >> j) & 1:
                    lo, hi = min(i, j), max(i, j)
                    rows[lo] ^= 1 << hi
        return cls(n, rows)

    @classmethod
    def from_vector(cls, n, vec):
        """From a coefficient vector indexed by pair_index(n)."""
        rows = [0] * n
        for k, (i, j) in enumerate(pair_list(n)):
            if (vec >> k) & 1:
                rows[i] ^= 1 << j
        return cls(n, rows)

    def to_vector(self):
        vec = 0
        for k, (i, j) in enumerate(pair_list(self.n)):
            if (self.rows[i] >> j) & 1:
                vec |= 1 << k
        return vec

    # --- arithmetic ---------------------------------------------------------

    def __add__(self, other):
        if self.n != other.n:
            raise ValueError("dimension mismatch")
        return QuadForm(self.n, [a ^ b for a, b in zip(self.rows, other.rows)])

    def __eq__(self, other):
        return isinstance(other, QuadForm) and self.n == other.n and self.rows == other.rows

    def __hash__(self):
        return hash((self.n, self.rows))

    def is_zero(self):
        return not any(self.rows)

    def __call__(self, v):
        """q(v) in {0, 1}."""
        s = 0
        for i in range(self.n):
            if (v >> i) & 1:
                s ^= parity(self.rows[i] & v)
        return s

    def b(self, v, w):
        """The polar form b_q(v, w) = q(v + w) + q(v) + q(w)."""
        return self(v ^ w) ^ self(v) ^ self(w)

    def polar_rows(self):
        """Rows of the alternating matrix of b_q."""
        n = self.n
        B = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if (self.rows[i] >> j) & 1:
                    B[i] |= 1 << j
                    B[j] |= 1 << i
        return B

    def radical(self):
        """A basis of the radical R_q of b_q."""
        return kernel(self.polar_rows(), self.n)

    def rank(self):
        return self.n - len(self.radical())

    def character_sum(self):
        """S(q) = sum_v (-1)^q(v)."""
        return sum(1 - 2 * self(v) for v in range(1 << self.n))

    def type(self):
        """The type of q (Theorem 2.4)."""
        rad = self.radical()
        m = (self.n - len(rad)) // 2
        if any(self(r) for r in rad):
            return FormType("III", m)
        # q vanishes on R_q: the Arf invariant decides between I and II.
        return FormType("II" if self.normal_form().family == "II" else "I", m)

    def normal_form(self):
        """Reduce q to a normal form (2) (Theorem 2.4).

        Returns a :class:`NormalForm` with an adapted basis of V and the dual
        linear forms l_1, ..., l_t, so that
            q = l_1 l_2 + ... + l_{2m-1} l_{2m}                     (type I_m),
            q = ... + l_{2m-1} + l_{2m} + l_{2m-1} l_{2m}           (type II_m),
            q = l_1 l_2 + ... + l_{2m-1} l_{2m} + l_{2m+1}          (type III_m).
        """
        return _normal_form(self)

    def __repr__(self):
        return f"QuadForm({self.n}, {self})"

    def __str__(self):
        terms = []
        for i in range(self.n):
            for j in range(i, self.n):
                if (self.rows[i] >> j) & 1:
                    terms.append(f"x{i + 1}" if i == j else f"x{i + 1}x{j + 1}")
        return " + ".join(terms) if terms else "0"


_PAIRS = {}


def pair_list(n):
    """The index pairs (i, j), i <= j, in a fixed order."""
    if n not in _PAIRS:
        _PAIRS[n] = [(i, j) for i in range(n) for j in range(i, n)]
    return _PAIRS[n]


# ----------------------------------------------------------------------------
# Linear algebra over F_2 with bit masks
# ----------------------------------------------------------------------------

def kernel(rows, ncols):
    """Basis of {v : <row, v> = 0 for all rows} in F_2^ncols."""
    rows = [r for r in rows if r]
    pivots = []  # (pivot bit, reduced row)
    for r in rows:
        for pb, pr in pivots:
            if (r >> pb) & 1:
                r ^= pr
        if r:
            pb = r.bit_length() - 1
            pivots = [(b, (pr ^ r) if (pr >> pb) & 1 else pr) for b, pr in pivots]
            pivots.append((pb, r))
    pivot_bits = {pb for pb, _ in pivots}
    basis = []
    for f in range(ncols):
        if f in pivot_bits:
            continue
        v = 1 << f
        for pb, pr in pivots:
            if (pr >> f) & 1:
                v |= 1 << pb
        basis.append(v)
    return basis


def rank_of(vectors):
    """Rank over F_2 of a list of bit masks."""
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def invert(columns, n):
    """Given a basis (as columns) of F_2^n, return the rows of the inverse matrix.

    Row k of the result is the linear form giving the k-th coordinate with
    respect to the basis.
    """
    # Solve M X = I: augment and eliminate on rows of M.
    rows = []
    for i in range(n):
        r = 0
        for k, c in enumerate(columns):
            if (c >> i) & 1:
                r |= 1 << k
        rows.append([r, 1 << i])
    for col in range(n):
        piv = next((i for i in range(col, n) if (rows[i][0] >> col) & 1), None)
        if piv is None:
            raise ValueError("vectors are not a basis")
        rows[col], rows[piv] = rows[piv], rows[col]
        for i in range(n):
            if i != col and (rows[i][0] >> col) & 1:
                rows[i][0] ^= rows[col][0]
                rows[i][1] ^= rows[col][1]
    return [rows[k][1] for k in range(n)]


# ----------------------------------------------------------------------------
# Normal forms
# ----------------------------------------------------------------------------

@dataclass
class NormalForm:
    family: str
    m: int
    basis: list          # adapted basis of V: e_1, f_1, ..., e_m, f_m, (u), radical
    linear_forms: list   # l_1, ..., l_t (dual to the first t basis vectors)

    @property
    def type(self):
        return FormType(self.family, self.m)


def _make_hyperbolic(q, e, f):
    """Given b(e, f) = 1 and q(e) q(f) = 0, return (e', f') spanning the same
    plane with q(e') = q(f') = 0."""
    if q(e) and not q(f):
        e, f = f, e
    if q(f):  # now q(e) = 0
        f ^= e
    assert q(e) == 0 and q(f) == 0 and q.b(e, f) == 1
    return e, f


def _normal_form(q):
    n = q.n
    work = [1 << i for i in range(n)]
    pairs, rad = [], []
    while work:
        e = work.pop()
        idx = next((k for k, w in enumerate(work) if q.b(e, w)), None)
        if idx is None:
            rad.append(e)
            continue
        f = work.pop(idx)
        work = [w ^ (e if q.b(w, f) else 0) ^ (f if q.b(w, e) else 0) for w in work]
        pairs.append((e, f))

    # Radical: q is linear there.  Pick u with q(u) = 1 if possible.
    u = next((r for r in rad if q(r)), None)
    if u is not None:
        rad = [r ^ u if q(r) else r for r in rad if r != u]

    hyper, elliptic = [], []
    for e, f in pairs:
        if q(e) and q(f):
            elliptic.append((e, f))
        else:
            hyper.append(_make_hyperbolic(q, e, f))

    # E + E = H + H.
    while len(elliptic) >= 2:
        (e1, f1), (e2, f2) = elliptic.pop(), elliptic.pop()
        hyper.append(_make_hyperbolic(q, e1 ^ e2, f1 ^ e1 ^ e2))
        hyper.append(_make_hyperbolic(q, e2, f1 ^ f2))

    # E + L = H + L.
    if elliptic and u is not None:
        e, f = elliptic.pop()
        hyper.append(_make_hyperbolic(q, e ^ u, f))

    basis = [v for pair in hyper for v in pair]
    if elliptic:
        family = "II"
        basis += list(elliptic[0])
    elif u is not None:
        family = "III"
    else:
        family = "I"
    m = len(hyper) + len(elliptic)
    if u is not None:
        basis.append(u)
    t = len(basis)
    basis += rad
    duals = invert(basis, n)
    nf = NormalForm(family, m, basis, duals[:t])
    assert _check_normal_form(q, nf), "internal error in normal form reduction"
    return nf


def normal_form_of_type(n, T, forms):
    """The normal form of type T written in the linear forms ``forms``."""
    q = QuadForm.zero(n)
    k = T.m - (1 if T.family == "II" else 0)
    for i in range(k):
        q = q + QuadForm.product(n, forms[2 * i], forms[2 * i + 1])
    if T.family == "II":
        a, b = forms[2 * k], forms[2 * k + 1]
        q = q + QuadForm.linear(n, a) + QuadForm.linear(n, b) + QuadForm.product(n, a, b)
    if T.family == "III":
        q = q + QuadForm.linear(n, forms[2 * T.m])
    return q


def _check_normal_form(q, nf):
    return normal_form_of_type(q.n, nf.type, nf.linear_forms) == q
