"""Two families of equilateral lattice pentagons. Run with Python 3.9 or later.

For a prime p in the 60 residue classes below, edges(*parameters(p))
returns five integer vectors of squared length 2*p with sum zero.
The coefficient checks are identities. The distance checks are finite examples.
"""
from itertools import combinations, permutations
from math import gcd, isqrt

# Each row (u, v) gives one edge x*u + y*v. The key a is the leading
# coefficient of Q_a(x, y) = a*x^2 + x*y + (135/a)*y^2.
F = {
    5: [((1, -3, 0), (7, 2, -1)), ((0, 1, 3), (-7, -2, 1)),
        ((-1, 0, -3), (2, 7, -1)), ((0, 1, -3), (-7, -2, -1)),
        ((0, 1, 3), (5, -5, 2))],
    3: [((-1, 2, 1), (5, -1, 8)), ((-1, -2, 1), (8, -5, -1)),
        ((1, -2, 1), (-1, -5, -8)), ((-1, 1, -2), (-7, 4, 5)),
        ((2, 1, -1), (-5, 7, -4))],
}


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def triple(u, v, w):
    a, b, c = v
    d, e, f = w
    return dot(u, (b*f-c*e, c*d-a*f, a*e-b*d))


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def edges(a, x, y):
    return [tuple(x*i + y*j for i, j in zip(u, v)) for u, v in F[a]]


def H(s, t):
    return s*s + s*t + 3*t*t


def target(p):
    return (p % 120 in (29, 71, 101, 119) and p % 11 in (1, 3, 4, 5, 9)
            and p % 7 in (3, 5, 6))


def parameters(p):
    """Return (a, x, y) for a prime p satisfying target(p)."""
    assert target(p)
    # By quadratic reciprocity -11 is a square modulo p.
    if p % 8 == 7:
        B = pow(-11, (p+1)//4, p)
    else:
        assert p % 8 == 5
        B = pow(-11, (p+3)//8, p)
        if (B*B + 11) % p:
            B = B * pow(2, (p-1)//4, p) % p  # multiply by a square root of -1
    assert (B*B + 11) % p == 0
    if B % 2 == 0:
        B -= p

    # Reduce the form (A,B,C) of discriminant -11, tracking its value p at (s,t).
    A, s, t = p, 1, 0
    while True:
        k = (B+A) // (2*A)
        B, s = B-2*k*A, s+k*t
        C, r = divmod(B*B+11, 4*A)
        assert r == 0 and A*s*s+B*s*t+C*t*t == p
        if C >= A:
            break
        A, s, t = C, t, s
    assert A == 1 and abs(B) == 1 and C == 3
    t *= B
    assert H(s, t) == p

    # Conjugation preserves H and exchanges slopes 0 and 6, and 1 and 5, mod 7.
    if s % 7 and (s+2*t) % 7:
        s, t = s+t, -t
    if s % 7 == 0:
        y = s//7
        return 3, t+y, y
    assert (s+2*t) % 7 == 0
    y = -(s+2*t)//7
    return 5, t+2*y, y


def check_pentagon(p, a, x, y):
    assert a*x*x+x*y+(135//a)*y*y == p
    pts = [(0, 0, 0)]
    for e in edges(a, x, y):
        assert dot(e, e) == 2*p
        pts.append(tuple(i+j for i, j in zip(pts[-1], e)))
    assert pts[-1] == pts[0]
    pts = pts[:-1]
    assert len(set(pts)) == 5
    # The origin and three independent vertices span space.
    assert any(triple(*xyz) for xyz in combinations(pts[1:], 3))
    D = [[sum((i-j)**2 for i, j in zip(u, v)) for v in pts] for u in pts]
    assert sum(all(D[i][j] == D[f[i]][f[j]] for i in range(5) for j in range(i))
               for f in permutations(range(5))) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    for a, rows in F.items():
        assert len(rows) == 5
        for col in zip(*rows):
            assert [sum(z) for z in zip(*col)] == [0, 0, 0]
        for u, v in rows:
            assert (dot(u, u), dot(u, v), dot(v, v)) == (2*a, 1, 270//a)
    # Three evaluations determine a homogeneous binary quadratic form.
    for x, y in ((1, 0), (0, 1), (1, 1)):
        assert H(-2*x-3*y, x-2*y) == 5*x*x+x*y+27*y*y
        assert H(7*y, x-y) == 3*x*x+x*y+45*y*y
    assert [r for r in range(7) if H(r, 1) % 7 in (3, 5, 6)] == [0, 1, 5, 6]
    units = [r for r in range(9240) if gcd(r, 9240) == 1]
    classes = [r for r in units if target(r)]
    assert (len(classes), len(units)) == (60, 1920)
    # The first prime in each class is at most 42101. This also covers
    # every qualifying prime below 9240, including both square root cases.
    primes = []
    for r in classes:
        p = next(n for n in range(r, 42102, 9240) if prime(n))
        primes.append(p)
        check_pentagon(p, *parameters(p))
    for p, a, x, y in ((269, 5, 2, 3), (311, 5, -4, 3),
                       (719, 3, -1, 4), (1109, 3, -19, 1)):
        assert p in primes and gcd(p, 539) == 1
        check_pentagon(p, a, x, y)
        print(p, edges(a, x, y))
    print("OK. 60/1920 = 1/32. First prime checked in every class.")
    print("Primes checked below 9240:", sum(p < 9240 for p in primes))
