"""Elementary arithmetic over Q: factorisation, Legendre and Hilbert symbols.

Places of Q are written as the string ``"inf"`` (the real place) or as an odd
prime ``p``.  The place 2 is never needed: by Hilbert reciprocity, equation (4)
of the paper, a product of Hilbert symbols that is 1 at every other place is
also 1 at 2.
"""

from math import isqrt

INF = "inf"


def factorize(n):
    """Return the prime factorisation of a nonzero integer as ``{p: e}``.

    The sign is ignored.  Trial division is enough for the small integers that
    occur as generators of multiquadratic fields.
    """
    n = abs(int(n))
    if n == 0:
        raise ValueError("cannot factorise 0")
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def squarefree_part(n):
    """The squarefree integer in the class of ``n`` modulo squares (keeps the sign)."""
    n = int(n)
    if n == 0:
        raise ValueError("0 has no squarefree part")
    r = -1 if n < 0 else 1
    for p, e in factorize(n).items():
        if e % 2:
            r *= p
    return r


def valuation(n, p):
    """The p-adic valuation of a nonzero integer."""
    n = abs(int(n))
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def legendre(a, p):
    """The Legendre symbol (a/p) for an odd prime p, as 1, -1 or 0."""
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def hilbert_symbol(a, b, v):
    """The Hilbert symbol (a, b)_v in {1, -1} for nonzero integers a, b.

    ``v`` is ``"inf"`` or an odd prime.  For odd p this is the formula of
    Lemma 3.1 (Serre, A Course in Arithmetic, Ch. III, Thm. 1).
    """
    if v == INF:
        return -1 if (a < 0 and b < 0) else 1
    p = v
    if p == 2:
        raise ValueError("the place 2 is not needed and not implemented")
    alpha, beta = valuation(a, p), valuation(b, p)
    u, w = a // p ** alpha, b // p ** beta
    s = 1
    if alpha * beta * ((p - 1) // 2) % 2:
        s = -s
    if beta % 2:
        s *= legendre(u, p)
    if alpha % 2:
        s *= legendre(w, p)
    return s


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def is_sum_of_two_squares(n):
    """True if the positive integer n is a sum of two integer squares."""
    if n <= 0:
        return False
    return all(e % 2 == 0 for p, e in factorize(n).items() if p % 4 == 3)


def two_squares(n):
    """Return (s, t) with s^2 + t^2 = n and t > 0, or None.

    Among all representations, the one with the smallest s >= 0 is returned.
    """
    if not is_sum_of_two_squares(n):
        return None
    for s in range(isqrt(n) + 1):
        r = n - s * s
        if r > 0 and is_square(r):
            return s, isqrt(r)
    return None


def solve_legendre(a, b, bound=200):
    """Find integers (x, y, z) with z^2 = a x^2 + b y^2, x != 0, y != 0, z > 0.

    Used for D_8-blocks (Lemma 4.2): then theta = z + x sqrt(a) satisfies
    z^2 - a x^2 = b y^2.  Searches |x|, y <= bound by increasing size and
    returns None if nothing is found.  A solution exists if and only if the
    pair (a, b) splits (Hasse-Minkowski).
    """
    for size in range(1, bound + 1):
        for x in range(1, size + 1):
            for y in range(1, size + 1):
                if max(x, y) != size:
                    continue
                r = a * x * x + b * y * y
                if r > 0 and is_square(r):
                    return x, y, isqrt(r)
    return None


def sums_of_three_squares(N):
    """All integer vectors (x, y, z) with x^2 + y^2 + z^2 = N."""
    out = []
    r = isqrt(N)
    for x in range(-r, r + 1):
        rx = N - x * x
        ry = isqrt(rx)
        for y in range(-ry, ry + 1):
            rz = rx - y * y
            if is_square(rz):
                z = isqrt(rz)
                out.append((x, y, z))
                if z:
                    out.append((x, y, -z))
    return out
