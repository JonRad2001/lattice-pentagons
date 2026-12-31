"""Exact certificates for equilateral lattice pentagons. Run with Python 3.9+.

The minimum search assumes the exceptional prime and sign restrictions.
The mirror search lists squarefree m with 2m in T for s = 1, 3, 5, 7.
"""

from itertools import combinations, product
from math import gcd, isqrt, prod


def gram(t, d):
    """Recover the step Gram matrix from d[i] = |s[i] + s[i+1]|^2."""
    assert t > 0 and t % 4 == 2 and len(d) == 5
    assert all(n > 0 and n % 2 == 0 for n in d)
    G = [[0] * 5 for _ in range(5)]
    for i in range(5):
        j, k, opp = (i + 1) % 5, (i + 2) % 5, (i + 3) % 5
        G[i][i] = t
        G[i][j] = G[j][i] = d[i] // 2 - t
        # By closure, |s[i] + s[j] + s[k]|^2 = d[opp].
        G[i][k] = G[k][i] = (d[opp] + t - d[i] - d[j]) // 2
    assert all(sum(row) == 0 for row in G)
    return G


def det(A):
    if not A:
        return 1
    return sum((-1)**j * x * det([r[:j] + r[j+1:] for r in A[1:]])
               for j, x in enumerate(A[0]) if x)


def factors(n):
    """Return prime exponents by trial division."""
    assert n > 0
    result = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            result[p] = result.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        result[n] = 1
    return result


def kernel(n):
    return prod(p for p, e in factors(n).items() if e % 2)


def failures(m, D):
    """Primes failing the three square tests, including the shared factors."""
    U = gcd(m, D)
    V, M = D // U, m // U
    return {p for n, a in ((V, -2*m), (M, -D), (U, -2*M*V))
            for p in factors(n) if pow(a, (p-1)//2, p) != 1}


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def sphere(t):
    """All integral triples of squared norm t."""
    r = isqrt(t)
    for a, b in product(range(-r, r + 1), repeat=2):
        n = t - a*a - b*b
        if n >= 0 and isqrt(n)**2 == n:
            for c in {isqrt(n), -isqrt(n)}:
                yield a, b, c


def pair_exists(t, x):
    """Independent finite check. A signed permutation sorts the first step."""
    points = list(sphere(t))
    return any(dot(u, v) == x for u in points if u[0] >= u[1] >= u[2] >= 0
               for v in points)


def check(t, d, g, volume, v5, bad, steps=()):
    G = gram(t, d)
    assert tuple(2*t + 2*G[i][(i+1) % 5] for i in range(5)) == d
    assert gcd(*(a for row in G for a in row)) == g
    # All principal minors certify positive semidefiniteness and rank three.
    for size in range(1, 6):
        for I in combinations(range(5), size):
            h = det([[G[i][j] for j in I] for i in I])
            assert h >= 0 and (size < 4 or h == 0)
            if size == 3:
                assert isqrt(h)**2 == h
                if I == (0, 1, 2):
                    assert h == volume**2 > 0

    x = G[0][1]
    m = kernel(t // 2)
    assert x % 2 and factors(t*t - x*x).get(5, 0) == v5
    exceptional = t % 60 in (22, 58)
    if g == 1:
        assert bool(bad) == (exceptional and all((z - 4*t) % 5 == 0 for z in d))
    for y in {a for row in G for a in row if a % 2}:
        n = t*t - y*y
        assert failures(m, kernel(n)) == bad
        if g == 1:
            assert bool(bad) == (exceptional and factors(n).get(5, 0) % 2 == 1)
    assert len(bad) % 2 == 0 and all(p <= 5 or g % p == 0 for p in bad)
    if g == 1 and bad:
        assert all((a - t) % 5 == 0 for row in G for a in row)
        assert all((G[i][j] - t) % 3 == 0 for i, j in product(range(4), repeat=2))
        assert all((G[i][4] + t) % 3 == 0 for i in range(4))

    if bad:
        assert not pair_exists(t, x)  # Even the first two steps are impossible.
    else:
        assert [sum(c) for c in zip(*steps)] == [0, 0, 0]
        assert [[dot(u, v) for v in steps] for u in steps] == G
    print(t, d, "g =", g, "x =", x, "m =", m, "D =", kernel(t*t - x*x),
          "sqrt(det G_123) =", volume, "v5 =", v5, "failed primes =", sorted(bad))


def candidates(t):
    """Count necessary patterns on the four steps with equal signs modulo 3."""
    # Label edge ij by (t - G[i][j])/15. A zero label allows repeated steps.
    # For any triangle the following h is its principal determinant divided by
    # 15^2. In rank three every such determinant is a square if one is a
    # positive square, by rational change of basis (or it is zero).
    triangles = set()
    for a, b, c in product(range(2*t//15 + 1), repeat=3):
        h = t * (4*a*b - (a+b-c)**2) - 30*a*b*c
        if h >= 0 and isqrt(h)**2 == h:
            triangles.add((a, b, c))
    count = 0
    for a, b, d in triangles:
        for i, c, e in triangles:
            if i == a:
                # Labels a,b,c,d,e,f on 12,13,14,23,24,34 sum to t/2
                # since the sum of the four steps has squared norm t.
                f = t//2 - a - b - c - d - e
                if (b, c, f) in triangles and (d, e, f) in triangles:
                    count += 1
    return count


def mirror_steps(m, s, a, q, z):
    """Construct steps in the order -e, xe+u, ye+v, ye-v, xe-u."""
    A, b = 4*s*s - a*a, s - a

    def step(k, E, w, side):
        return tuple((k*c + side*r) // 2 for c, r in zip(E, w))

    # Here gcd(a,s) = 1, so e = sE. Put n = (2u cross E)/(2m).
    # Indeed 2u and E agree mod 2. At every odd prime dividing m they
    # are orthogonal isotropic vectors, hence their cross product vanishes.
    # Thus n is integral, of norm squared A. Signed permutations sort n.
    for n in sphere(A):
        if not n[0] >= n[1] >= n[2] >= 0:
            continue
        for E in sphere(2*m):
            if dot(E, n):
                continue
            U = tuple(E[i-2]*n[i-1] - E[i-1]*n[i-2] for i in range(3))
            for sign in (-1, 1):
                Av = [q*r + sign*2*m*z*h for r, h in zip(U, n)]
                if any(c % A for c in Av):
                    continue
                V = [2*c // A for c in Av]
                # All coordinates of n are odd, so U = E mod 2.
                return (tuple(-s*c for c in E), step(a, E, U, 1), step(b, E, V, 1),
                        step(b, E, V, -1), step(a, E, U, -1))
    return None


def check_reflection(steps, t):
    """Reflection across the perpendicular bisector of the first edge."""
    P = [(0, 0, 0)]
    for w in steps:
        P.append(tuple(x + y for x, y in zip(P[-1], w)))
    assert P[-1] == P[0] and len(set(P)) == 5
    e = tuple(-c for c in steps[0])
    for i, X in enumerate(P[:5]):
        Y = P[(1-i) % 5]
        assert all(t*(x-y) == (2*dot(e, X) + t)*c for x, y, c in zip(X, Y, e))


def mirrors(s):
    """Enumerate parameters for t in T, choosing a odd, q >= 0 and z > 0."""
    for a in range(2 - s, 2*s, 2):
        b = s - a
        if not b:  # Opposite middle steps. Also D = 3 is excluded on T.
            continue
        assert gcd(a, s) == 1  # We use only s = 1, 3, 5, 7.
        A, B = 4*s*s - a*a, 4*s*s - b*b
        H = A*B // 4
        for q in range(isqrt(H - 1) + 1):
            # H - q^2 = 2m z^2 determines the squarefree m and z uniquely.
            if (H - q*q) % 2:
                continue
            r = (H - q*q) // 2
            m = kernel(r)
            if m % 2 == 0 or not any(p % 3 == 2 for p in factors(m)):
                continue
            z = isqrt(r // m)
            assert H == q*q + 2*m*z*z and 128*m < 225*s**4
            steps = mirror_steps(m, s, a, q, z)
            assert (steps is None) == bool(failures(m, kernel(A)))
            if steps is None:
                continue
            t = 2*m*s*s
            h, k = 2*m*s*(2*s - a), 2*t + m*(a*b + 2*q)
            G = gram(t, (h, k, 2*m*b*b, k, h))
            assert [[dot(u, v) for v in steps] for u in steps] == G
            assert gcd(*(x for row in G for x in row)) == m
            assert det([row[:3] for row in G[:3]]) == (2*m*m*s*z)**2
            check_reflection(steps, t)
            yield m, a, b, q, z


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")

    # Arguments after the diagonals are content, sqrt(det G_123), valuation
    # at 5 for the first pair, failed primes, and (when possible) the steps.
    check(6, (6, 14, 10, 10, 20), 1, 12, 0, set(),
          ((2, 1, 1), (-1, -2, 1), (-2, 1, 1), (-1, -1, -2), (2, 1, -1)))
    check(118, (442, 82, 262, 312, 42), 1, 420, 1, {3, 5})
    check(118, (50, 398, 68, 98, 238), 1, 90, 2, set(),
          ((9, 6, 1), (-9, -1, -6), (-9, -6, 1), (3, 10, 3), (6, -9, 1)))
    check(202, (538, 298, 298, 618, 48), 1, 2610, 1, {3, 5})
    check(202, (50, 774, 212, 232, 646), 1, 300, 2, set(),
          ((12, 7, 3), (-7, -12, -3), (-11, -9, 0), (3, 7, -12), (3, 7, 12)))
    check(238, (574, 154, 168, 168, 154), 7, 1764, 0, {3, 7})
    check(1386, (3850, 770, 1232, 1232, 770), 77, 23716, 2, {7, 11})

    # Exhaust both exceptional progressions up to their first obstructions.
    for t, expected in ((22, 0), (58, 0), (82, 0), (118, 96), (142, 0), (202, 72)):
        assert candidates(t) == expected
    print("First primitive obstructions at t = 118 and 202.")

    # At t = 198 divide the steps by 3 to get squared norm 22.
    check(198, (66, 286, 88, 286, 66), 11, 1452, 0, set(),
          ((-9, -9, -6), (2, 13, 5), (-7, -7, 10), (1, 1, -14), (13, 2, 5)))
    for s, count, distinct in ((1, 0, 0), (3, 6, 6), (5, 21, 12), (7, 29, 27)):
        rows = list(mirrors(s))
        values = sorted({row[0] for row in rows})
        assert len(rows) == count and len(values) == distinct
        print("s =", s, "mirror parameters =", count, "values of m =", values)
    print("All checks passed.")
