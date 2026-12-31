# Five diagonals and the symmetries of lattice pentagons

[Preprint v1](Diagonals.pdf) · 31 December 2026 · [LaTeX source](Diagonals.tex)
Project lead [Jonathan Radeck](https://github.com/JonRad2001)

For an explicit set of primes of relative density $1/32$, a lattice pentagon of squared side length $2p$ exists, every such lattice pentagon has trivial point symmetry group, and a rational pentagon at that length can have a mirror plane. The paper gives a geometric answer to [Question 1 of Brouwer, Joe and Noble, p. 14](https://math.colgate.edu/~integers/a5Proc23/a5Proc23.pdf#page=14). It proves their Conjecture 1 on this family. The full conjecture remains outside the result.

## Try a pentagon

For $p=311$ take the following five steps, beginning at the origin.

```text
(17, 18, -3)   (-21, -10, -9)   (10, 21, 9)   (-21, -10, 9)   (15, -19, -6)
```

Each step has squared length $622$. The steps sum to zero. Squaring the sums of cyclically consecutive pairs gives the five squared diagonal lengths $224,242,566,886,1106$. All are different. Theorem D proves that **every** lattice pentagon at this length is asymmetric, including shapes with repeated diagonal lengths.

## What the criteria decide

- Sections 2 and 3 give two linear families of steps and a reduction to a form of discriminant $-11$. The primes covered satisfy all three rows of the residue table on page 1. The first row alone forces asymmetry whenever a lattice pentagon exists.
- Sections 4 to 8 test whether five squared diagonals in cyclic order arise from a lattice pentagon at a given squared side length in the set $\mathcal T$ of Brouwer, Joe and Noble. The classification is up to Euclidean congruence. It can identify distinct placements in the lattice.
- Sections 9 to 11 characterize actual reflection and count mirror shapes. Sections 12 to 14 treat half-turns and recover the full symmetry group from the diagonal data. The [midpoint condition of Joe and Noble](https://arxiv.org/pdf/2303.09513#page=10) can hold for either type of involution.

The [rational pentagon paper](https://isitsolved.com/journal/2612.02140/symmetric-pentagons-and-induced-cycles-in-rational-three) provides the reflected rational examples. The [coplanar cycle paper](https://isitsolved.com/journal/2612.02141/odd-coplanar-vector-cycles-in-three-dimensions) supplies the plane criterion used in Theorem A.

## Reproduce the checks

Use Python 3.9 or later with assertions enabled. Both scripts use only the standard library. Run from the repository root.

```sh
python check.py
python gitter5.py
```

[check.py](check.py) checks Gram matrices, principal minors and local tests, searches for the first primitive obstructions and verifies the small mirror examples. It ends with `All checks passed.` Its function `gram(t, d)` expects the full squared diagonal lengths $\delta_i$.

[gitter5.py](gitter5.py) checks the linear families, counts 60 of 1,920 reduced residue classes and tests the first prime in each class. This includes all 36 qualifying primes below 9,240. Each example is tested against all 120 permutations of its vertices. The infinite family follows from the proof in the paper.

### Count the mirror shapes

This additional check uses the two orders of the pairs and the possible signs of $q$ from Section 10. It reduces each diagonal list under cyclic shifts and reversal. The sets are indexed by squared side length as well as the five diagonal data.

```python
from check import mirrors

for s, expected in ((1, 0), (3, 22), (5, 84), (7, 116)):
    shapes = set()
    for m, a, b, q, z in mirrors(s):
        t = 2*m*s*s
        for x, y in ((a, b), (b, a)):
            for Q in {q, -q}:
                h = 2*m*s*(2*s-x)
                k = 2*t + m*(x*y + 2*Q)
                d = (h, k, 2*m*y*y, k, h)
                assert (2*t - d[0] - d[4])**2 == 4*t*d[2]
                key = min(r[i:] + r[:i] for r in (d, d[::-1]) for i in range(5))
                assert (t, key) not in shapes
                shapes.add((t, key))
    assert len(shapes) == expected
    print(s, len(shapes))
```

### Distinguish the two involutions

The examples at $t=94$ and $t=198$ have the same symmetry on the five labels. The test in Section 14 distinguishes a half-turn from a mirror reflection.

```python
from itertools import permutations

def verify(steps, t, expected, mirror):
    points = [(0, 0, 0)]
    for v in steps:
        assert sum(x*x for x in v) == t
        points.append(tuple(x+y for x, y in zip(points[-1], v)))
    assert points.pop() == points[0] and len(set(points)) == 5
    D = [[sum((x-y)**2 for x, y in zip(u, v)) for v in points] for u in points]
    d = tuple(D[i][(i+2) % 5] for i in range(5))
    assert d == expected
    group = [f for f in permutations(range(5))
             if all(D[i][j] == D[f[i]][f[j]] for i in range(5) for j in range(i))]
    assert group == [(0, 1, 2, 3, 4), (1, 0, 4, 3, 2)]
    assert ((2*t - d[0] - d[4])**2 == 4*t*d[2]) == mirror
    print(t, d, "mirror" if mirror else "half-turn")

verify([(3,-9,-2), (-9,-3,-2), (-9,2,3), (6,7,3), (9,3,-2)],
       94, (196,326,126,326,196), False)
verify([(-9,-9,-6), (2,13,5), (-7,-7,10), (1,1,-14), (13,2,5)],
       198, (66,286,88,286,66), True)
```

## Rebuild the PDF

Use Python 3.10 or later, pypdf, ReportLab and pdfLaTeX with the packages listed in [Diagonals.tex](Diagonals.tex).

```sh
python build.py
```

[build.py](build.py) runs pdfLaTeX three times with shell escape disabled. It checks the log, page count and bookmarks, adds running heads and page numbers, and writes [Diagonals.pdf](Diagonals.pdf). Both drawings use TikZ. Two builds with Python 3.13.17, pypdf 7.1.0, ReportLab 5.1.3 and MiKTeX 25.12 gave identical files. Other toolchains may produce different bytes.

## Contributions and scope

Jonathan Radeck leads the project. GPT-6.3 Astra in Codex developed the proofs, manuscript and computations. Gemini 4 Neon checked the manuscript and suggested two clarifications about rational scaling and step denominators. No human peer review or formal verification of this paper is claimed. The [earlier formal definition](https://github.com/JonRad2001/rational-pentagons/blob/8f41c635137b7f8339780b5175a85ea4de44fc74/SymmetricPentagons.lean#L28-L32) concerns the midpoint condition in rational three-space.
