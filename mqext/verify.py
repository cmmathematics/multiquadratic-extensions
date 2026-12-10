"""Optional: confirm Gal(K(sqrt theta)/Q) with PARI/GP (needs ``pip install cypari2``).

For a group G_q of type T_m over K of degree 2^n we have (Lemma 2.2):

* |G_q| = 2^(n+1),
* the centre is F_2 x R_q, so |Z(G_q)| = 2^(n - 2m + 1),
* (a, v)^2 = (q(v), 0), so the number of elements of order 4 is
  2^n - S(q), with S(q) = 2^(n-m), -2^(n-m), 0 in types I, II, III.

These three numbers determine the type (they give the rank and S(q)), so
comparing them with the Galois group computed by PARI is an independent
check of the construction.
"""

from .construct import charpoly, integral_theta, KElement


def expected_invariants(n, T):
    S = {"I": 2 ** (n - T.m), "II": -(2 ** (n - T.m)), "III": 0}[T.family]
    return {"order": 2 ** (n + 1), "centre": 2 ** (n - 2 * T.m + 1), "order4": 2 ** n - S}


def _group_invariants(perms):
    perms = [tuple(p) for p in perms]
    ident = tuple(range(len(perms[0])))

    def mul(p, q):
        return tuple(p[i] for i in q)

    def order(p):
        k, x = 1, p
        while x != ident:
            x = mul(x, p)
            k += 1
        return k

    centre = [z for z in perms if all(mul(z, g) == mul(g, z) for g in perms)]
    return {"order": len(perms), "centre": len(centre),
            "order4": sum(1 for g in perms if order(g) == 4)}


def galois_invariants(theta, tries=10):
    """Compute (order, |centre|, #elements of order 4) of Gal(K(sqrt theta)/Q)
    with PARI, using a primitive element sqrt(theta) + beta."""
    try:
        import cypari2
    except ImportError as e:
        raise ImportError("this check needs PARI: pip install cypari2") from e
    pari = cypari2.Pari()
    pari.allocatemem(2 * 10 ** 9, silent=True) if hasattr(pari, "allocatemem") else None
    K = theta.K
    theta = integral_theta(theta)
    for k in range(tries):
        beta = KElement(K, {1 << i: (i + 1) + k * (2 * i + 1) for i in range(K.n)})
        coeffs = charpoly(theta, beta)
        P = pari.Pol([int(c) for c in reversed(coeffs)])
        if pari.polisirreducible(P):
            break
    else:
        raise RuntimeError("no primitive element found")
    G = pari.galoisinit(P)
    perms = [[int(x) - 1 for x in g] for g in pari("(G) -> G.group")(G)]
    return _group_invariants(perms)


def verify(theta, T):
    """True if Gal(K(sqrt theta)/Q) has the invariants of the group of type T."""
    return galois_invariants(theta) == expected_invariants(theta.K.n, T)
