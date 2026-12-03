"""Multiquadratic fields K = Q(sqrt d_1, ..., sqrt d_n), the Kummer group and W_K.

Notation follows Section 3 of the paper:

* ``Delta_K`` is the Kummer group, an F_2-vector space with basis d_1..d_n.
  An element is stored as a bit mask ``a`` (bit i <-> d_i) and printed as the
  squarefree integer lambda(a) = prod d_i^{a_i} (modulo squares).
* ``S_K`` is the set of places: "inf" and the odd primes dividing d_1...d_n.
* ``Phi_{K,v}(q) = prod_{i<=j} (d_i, d_j)_v^{c_ij}`` and
  ``W_K = ker Phi_K`` is the set of q with Phi_{K,v}(q) = 1 for all v in S_K.
"""

from .arith import INF, factorize, hilbert_symbol, legendre, squarefree_part, valuation
from .forms import QuadForm, kernel, pair_list, rank_of


class MultiquadraticField:
    """K = Q(sqrt d_1, ..., sqrt d_n) with independent d_i.

    >>> K = MultiquadraticField([3, 7, 11])
    >>> K.places
    ['inf', 3, 7, 11]
    """

    def __init__(self, generators):
        d = [squarefree_part(x) for x in generators]
        if any(x == 1 for x in d):
            raise ValueError("generators must not be squares")
        self.d = d
        self.n = len(d)
        primes = sorted({p for x in d for p in factorize(x)})
        self._primes = primes  # all primes, including 2
        # exponent vectors over "primes" -1, p_1, p_2, ... (bit 0 is the sign)
        self._vec = [self._exponent_vector(x) for x in d]
        if rank_of(self._vec) != self.n:
            raise ValueError("generators are not independent modulo squares")
        self.odd_primes = [p for p in primes if p != 2]
        self.places = [INF] + self.odd_primes
        self._solver = self._build_solver()

    def __repr__(self):
        inner = ", ".join(f"√{x}" for x in self.d)
        return f"Q({inner})"

    # --- the Kummer group -----------------------------------------------------

    def _exponent_vector(self, x):
        v = 1 if x < 0 else 0
        f = factorize(x)
        for k, p in enumerate(self._primes):
            if f.get(p, 0) % 2:
                v |= 1 << (k + 1)
        if any(p not in self._primes and e % 2 for p, e in f.items()):
            return None
        return v

    def _build_solver(self):
        # Row-reduce the exponent vectors of d_i, remembering combinations.
        piv = []  # (pivot bit, vector, combination mask)
        for i, v in enumerate(self._vec):
            c = 1 << i
            for pb, pv, pc in piv:
                if (v >> pb) & 1:
                    v ^= pv
                    c ^= pc
            pb = v.bit_length() - 1
            piv.append((pb, v, c))
        return piv

    def coords(self, delta):
        """The Kummer coordinates of a nonzero integer delta, or ValueError if
        delta is not in Delta_K (i.e. sqrt(delta) is not in K)."""
        v = self._exponent_vector(int(delta))
        if v is None:
            raise ValueError(f"{delta} is not in the Kummer group of {self}")
        c = 0
        for pb, pv, pc in self._solver:
            if (v >> pb) & 1:
                v ^= pv
                c ^= pc
        if v:
            raise ValueError(f"{delta} is not in the Kummer group of {self}")
        return c

    def contains_sqrt(self, delta):
        try:
            self.coords(delta)
            return True
        except ValueError:
            return False

    def element(self, a):
        """lambda(a): the squarefree integer prod d_i^{a_i} modulo squares."""
        x = 1
        for i in range(self.n):
            if (a >> i) & 1:
                x *= self.d[i]
        return squarefree_part(x)

    def kummer_group(self):
        """All squarefree integers in Delta_K, indexed by their coordinates."""
        return [self.element(a) for a in range(1 << self.n)]

    # --- Hilbert symbols and W_K ------------------------------------------------

    def symbol(self, x, y, v):
        """(x, y)_v as an element of F_2 (0 for +1, 1 for -1)."""
        return 0 if hilbert_symbol(x, y, v) == 1 else 1

    def phi(self, q, v):
        """Phi_{K,v}(q) in {1, -1}."""
        s = 0
        for i, j in pair_list(self.n):
            if (q.rows[i] >> j) & 1:
                s ^= self.symbol(self.d[i], self.d[j], v)
        return -1 if s else 1

    def violations(self, q):
        """The set of places v in S_K with Phi_{K,v}(q) = -1."""
        return [v for v in self.places if self.phi(q, v) == -1]

    def phi_rows(self):
        """For each place v in S_K, the linear functional q -> Phi_{K,v}(q) on
        coefficient vectors (see QuadForm.to_vector)."""
        rows = []
        for v in self.places:
            r = 0
            for k, (i, j) in enumerate(pair_list(self.n)):
                if self.symbol(self.d[i], self.d[j], v):
                    r |= 1 << k
            rows.append(r)
        return rows

    def W_basis(self):
        """A basis of W_K = ker Phi_K as a list of QuadForms."""
        N = len(pair_list(self.n))
        return [QuadForm.from_vector(self.n, v) for v in kernel(self.phi_rows(), N)]

    def in_W(self, q):
        return not self.violations(q)

    # --- local data (Lemma 6.3) -------------------------------------------------

    def local_data(self):
        """Return (s_K, {p: (chi_p, f_p)}) as bit masks, as in equation (9) and
        Lemma 6.3 (see mqext.stats.field_rows for the resulting description of W_K)."""
        s = sum(1 << i for i, x in enumerate(self.d) if x < 0)
        data = {}
        for p in self.odd_primes:
            chi = sum(1 << i for i, x in enumerate(self.d) if valuation(x, p) % 2)
            f = 0
            for i, x in enumerate(self.d):
                xp = x // p ** valuation(x, p)
                if legendre(xp, p) == -1:
                    f |= 1 << i
            data[p] = (chi, f)
        return s, data
