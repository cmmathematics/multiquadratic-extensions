"""Which G-extensions does K admit?  (Theorems 3.3 and 3.4 of the paper.)

K admits a G-extension of type T exactly when W_K = ker Phi_K contains a
form of type T (Theorem 3.3).  From such a form, its normal form gives
generators a_1, b_1, ..., a_m, b_m (, c) in Delta_K satisfying Theorem 3.4.
"""

from .arith import INF, hilbert_symbol, legendre, valuation
from .forms import FormType, QuadForm, all_types, pair_list, rank_of


def _gray_enumerate(basis, n):
    """Yield all elements of the span of ``basis`` (QuadForms) via a Gray code."""
    q = QuadForm.zero(n)
    yield q
    for k in range(1, 1 << len(basis)):
        bit = (k & -k).bit_length() - 1
        q = q + basis[bit]
        yield q


def forms_in_W(K, limit=1 << 22):
    """Iterate over all forms in W_K (refuses if there are more than ``limit``)."""
    basis = K.W_basis()
    if (1 << len(basis)) > limit:
        raise ValueError(
            f"W_K has dimension {len(basis)}; enumerating 2^{len(basis)} forms "
            "is too expensive (raise `limit` to force it)")
    return _gray_enumerate(basis, K.n)


def generators_from_form(K, q):
    """Generators (a_1, b_1, ..., a_m, b_m[, c]) of Theorem 3.4 coming from q in W_K."""
    nf = q.normal_form()
    return nf.type, tuple(K.element(l) for l in nf.linear_forms)


def canonical_generators(T, gens):
    """Reorder generators without changing their meaning: each pair (a_i, b_i)
    is symmetric, and the pairs other than the last one in type II can be
    permuted."""
    m = T.m
    key = lambda x: (abs(x), x)
    pairs = [tuple(sorted(gens[2 * i:2 * i + 2], key=key)) for i in range(m)]
    fixed = [pairs.pop()] if T.family == "II" else []
    pairs.sort(key=lambda p: (key(p[0]), key(p[1])))
    out = [g for p in pairs + fixed for g in p]
    if T.family == "III":
        out.append(gens[-1])
    return tuple(out)


def _score(gens):
    return (max((abs(g) for g in gens), default=0), sum(abs(g) for g in gens), gens)


def admitted_types(K, nicest=True, limit=1 << 22):
    """Return ``{type: generators}`` for every type T that K admits.

    With ``nicest=True`` the generators with the smallest entries among all
    forms of that type in W_K are chosen.
    """
    best = {}
    for q in forms_in_W(K, limit):
        T, gens = generators_from_form(K, q)
        gens = canonical_generators(T, gens)
        if T not in best or (nicest and _score(gens) < _score(best[T])):
            best[T] = gens
    return dict(sorted(best.items()))


def admits(K, T):
    return T in admitted_types(K, nicest=False)


# ----------------------------------------------------------------------------
# Checking Theorem 3.4 directly
# ----------------------------------------------------------------------------

def check_generators(K, T, gens):
    """Check that ``gens`` satisfy the conditions of Theorem 3.4 for type T.

    This uses only the statement of Theorem 3.4 (independence, the condition
    at infinity and the Legendre-symbol condition at every odd p dividing
    d_1...d_n), not W_K, so it is an independent check.
    """
    gens = tuple(gens)
    if len(gens) != T.t:
        return False
    try:
        coords = [K.coords(g) for g in gens]
    except ValueError:
        return False
    if rank_of(coords) != T.t:
        return False
    m = T.m
    a = gens[0:2 * m:2]
    b = gens[1:2 * m:2]
    c = gens[2 * m] if T.family == "III" else None

    # condition at infinity
    N = sum(1 for i in range(m) if a[i] < 0 and b[i] < 0)
    if T.family == "II" and a[-1] * b[-1] < 0:
        N += 1
    if T.family == "III" and c < 0:
        N += 1
    if N % 2:
        return False

    # condition at every odd p dividing d_1 ... d_n
    for p in K.odd_primes:
        s = 1
        if T.family == "II":
            for i in range(m - 1):
                s *= hilbert_symbol(a[i], b[i], p)
            s *= hilbert_symbol(-a[-1], -b[-1], p)
        else:
            for i in range(m):
                s *= hilbert_symbol(a[i], b[i], p)
        if T.family == "III":
            if valuation(c, p) % 2:
                s *= legendre(-1, p)
        if s != 1:
            return False
    return True


# ----------------------------------------------------------------------------
# Obstruction sets
# ----------------------------------------------------------------------------

def obstructions(K, limit=1 << 22):
    """For every type T not admitted by K, the minimal sets S of places such
    that the conditions at the places of S alone cannot be met simultaneously.
    For example, Proposition 3.8 says that for n >= 3 the set {inf} is never
    one of them.

    Returns ``{type: [S, ...]}`` with each S a tuple of places.  This
    enumerates all of Quad(V), i.e. 2^{n(n+1)/2} forms, so it is meant for
    n <= 5.
    """
    n = K.n
    N = len(pair_list(n))
    if (1 << N) > limit:
        raise ValueError(f"enumerating 2^{N} forms is too expensive for n = {n}")
    places = K.places
    rows = K.phi_rows()
    # violation mask of each basis form x_i x_j
    basis = [QuadForm.from_vector(n, 1 << k) for k in range(N)]
    basis_mask = []
    for k in range(N):
        mk = 0
        for vi, r in enumerate(rows):
            if (r >> k) & 1:
                mk |= 1 << vi
        basis_mask.append(mk)

    masks = {T: set() for T in all_types(n)}
    q = QuadForm.zero(n)
    mask = 0
    masks[q.type()].add(mask)
    for k in range(1, 1 << N):
        bit = (k & -k).bit_length() - 1
        q = q + basis[bit]
        mask ^= basis_mask[bit]
        masks[q.type()].add(mask)

    out = {}
    nv = len(places)
    for T, ms in masks.items():
        if 0 in ms:
            continue
        obstructing = [S for S in range(1 << nv) if all(mm & S for mm in ms)]
        minimal = [S for S in obstructing
                   if not any((S2 & S) == S2 and S2 != S for S2 in obstructing)]
        out[T] = [tuple(places[i] for i in range(nv) if (S >> i) & 1) for S in minimal]
    return out


# ----------------------------------------------------------------------------
# Reports
# ----------------------------------------------------------------------------

def format_generators(T, gens):
    m = T.m
    pairs = [f"{gens[2 * i]},{gens[2 * i + 1]}" for i in range(m)]
    s = ";".join(pairs)
    if T.family == "III":
        s = f"{s};{gens[-1]}" if s else str(gens[-1])
        return s if m == 0 else f"({s})"
    return f"({s})"


def format_obstruction(S):
    return "×_{" + ",".join("∞" if v == INF else str(v) for v in S) + "}"


def report(K, with_obstructions=True):
    """A text table: for each nonabelian or C4 type, generators or obstructions."""
    adm = admitted_types(K)
    obs = obstructions(K) if with_obstructions and K.n <= 5 else {}
    lines = [f"K = {K},  S_K = {{{', '.join('∞' if v == INF else str(v) for v in K.places)}}}"]
    for T in all_types(K.n):
        if T == FormType("I", 0):
            continue
        group = T.group(K.n)
        if T in adm:
            entry = format_generators(T, adm[T])
        elif T in obs:
            entry = "  or  ".join(format_obstruction(S) for S in obs[T])
        else:
            entry = "not admitted"
        lines.append(f"  {T.name:6} {group:22} {entry}")
    return "\n".join(lines)
