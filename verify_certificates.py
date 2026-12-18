"""Exact integer, quadratic-field, and cyclotomic verification of all finite
examples and bounds in:
"Level-one periodicity of real self-affine tiles in all dimensions and
non-spectral critical self-similar tiles" by Shiwei Chen.

Requires Python 3.10+ (standard library only; zero floating-point arithmetic).
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product


@dataclass(frozen=True)
class Quad:
    """Exact element a + b*sqrt(2) in Q(sqrt(2))."""

    a: Fr = Fr(0)
    b: Fr = Fr(0)

    def __post_init__(self):
        object.__setattr__(self, "a", Fr(self.a))
        object.__setattr__(self, "b", Fr(self.b))

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __add__(self, other):
        z = quad(other)
        return Quad(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-quad(other))

    def __rsub__(self, other):
        return quad(other) - self

    def __mul__(self, other):
        z = quad(other)
        return Quad(self.a * z.a + 2 * self.b * z.b, self.a * z.b + self.b * z.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = quad(other)
        norm = z.a * z.a - 2 * z.b * z.b
        assert norm != 0
        return self * Quad(z.a / norm, -z.b / norm)

    def nonnegative(self):
        if self.a >= 0:
            return self.b >= 0 or self.a * self.a >= 2 * self.b * self.b
        return self.b > 0 and 2 * self.b * self.b >= self.a * self.a


def quad(z):
    return z if isinstance(z, Quad) else Quad(z)


Z = Quad()
I2 = ((1, 0), (0, 1))
O2 = ((0, 0), (0, 0))
C = ((0, -7), (1, 6))


def mat_mul(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def mat_scale(c, a):
    return tuple(tuple(c * x for x in row) for row in a)


def mat_add(a, b):
    return tuple(tuple(x + y for x, y in zip(r, s)) for r, s in zip(a, b))


def ident(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def mat_pow(a, n):
    out = ident(len(a))
    for _ in range(n):
        out = mat_mul(out, a)
    return out


def block_upper(a, e):
    return tuple(x + y for x, y in zip(a, e)) + tuple(x + y for x, y in zip(O2, a))


def exact_rank(a):
    rows = [[quad(x) for x in r] for r in a]
    rank = 0
    for j in range(len(a[0])):
        k = next((k for k in range(rank, len(rows)) if rows[k][j] != Z), None)
        if k is None:
            continue
        rows[rank], rows[k] = rows[k], rows[rank]
        piv = rows[rank][j]
        rows[rank] = [x / piv for x in rows[rank]]
        for k in range(rank + 1, len(rows)):
            rows[k] = [x - rows[k][j] * y for x, y in zip(rows[k], rows[rank])]
        rank += 1
    return rank


def verify_4d_irrational_example():
    """Verify Example 5.1: irrational 4D matrix A and Z^4 fundamental domain."""
    alpha, beta = Quad(3, 1), Quad(3, -1)
    for z in (alpha, beta):
        assert z * z - 6 * z + 7 == Z and (z - 1).nonnegative()
    p = mat_scale(Quad(1) / (alpha - beta), mat_add(C, mat_scale(-beta, I2)))
    assert mat_mul(p, p) == p and mat_mul(C, p) == mat_mul(p, C) == mat_scale(alpha, p)
    a = block_upper(C, p)
    nullities = [4 - exact_rank(mat_add(a, mat_scale(-z, ident(4)))) for z in (alpha, beta)]
    assert nullities == [1, 2]

    cinv = mat_scale(Fr(1, 7), ((6, 7), (-1, 0)))
    assert mat_mul(C, cinv) == I2
    for j in range(1, 7):
        cj = mat_pow(cinv, j)
        inv_j = block_upper(cj, mat_scale(-j, mat_mul(mat_pow(cinv, j + 1), p)))
        assert mat_mul(mat_pow(a, j), inv_j) == mat_scale(Quad(1), ident(4))

    candidates = set()
    for x, y in product(range(-19, 20), range(-4, 5)):
        if all((Quad(6, -3 * b) + s * (x + Quad(3, b) * y)).nonnegative() for s, b in product((-1, 1), repeat=2)):
            candidates.add((x, y))
    assert len(candidates) == 27
    columns = [tuple(r[0] for r in mat_pow(C, j)) for j in range(4)]

    def eval_word(d):
        return tuple(sum(t * v[j] for t, v in zip(d, columns)) for j in range(2))

    words = {eval_word(d) for d in product(range(7), repeat=4)}
    assert len(words) == 2401
    for x, y in candidates:
        if y < 0:
            x, y = -x, -y
        ds = (x, y, 0, 0) if y < 2 else (x + 7, -4, 1, 0) if y == 2 else (x + 14, y - 5, -4, 1)
        assert max(map(abs, ds)) <= 6 and eval_word(ds) == (x, y)
        assert eval_word([max(z, 0) for z in ds]) in words
        assert eval_word([max(-z, 0) for z in ds]) in words
    return {"conjugate_nullities": tuple(nullities), "neighbors_checked": len(candidates) - 1}


def verify_graph_counterexamples():
    """Verify Example 5.2 and Proposition 5.3."""
    def check_primitive(tiles, sub):
        for tile in tiles:
            expected = Counter(6 * x + r for x in tile for r in range(6))
            actual = Counter(6 * x + t + y for x in tile for j, t in sub for y in tiles[j])
            assert actual == expected and set(actual.values()) == {1} and len(tile) * len(sub) == 6

    bad = ((0, 1, 3), (0, 2, 3))
    check_primitive(bad, ((0, 0), (1, 2)))
    for tile in bad:
        assert {u - v for u in tile for v in tile} == set(range(-3, 4)) and len(tile) < 4

    shapes = ((0, 1), (0, 2))
    check_primitive(shapes, ((0, 0), (1, 2), (1, 3)))
    assert not any(x + y == y + z == x + z == 1 for x, y, z in product(range(2), repeat=3))

    s = {a + j for a in (0, 1, 5) for j in (0, 1)}
    assert s == {0, 1, 2, 5, 6} and {u - v for u in s for v in s} == set(range(-6, 7))
    return {"graph_vertices_refuted": 2, "exceptional_cells": len(s)}


# Exact cyclotomic arithmetic in Z[zeta_12] = Z[X] / (X^4 - X^2 + 1).
def build_roots12():
    out = [(1, 0, 0, 0)]
    for _ in range(12):
        a, b, c, d = out[-1]
        out.append((-d, a, b + d, c))
    assert out[0] == out[12] and len(set(out[:12])) == 12
    return out[:12]


ROOTS = build_roots12()
ZERO = (0, 0, 0, 0)


def mask12(exponents):
    coeff = [0, 0, 0, 0]
    for k in exponents:
        for j, v in enumerate(ROOTS[k % 12]):
            coeff[j] += v
    return tuple(coeff)


def abs_sq12(v):
    return tuple(
        sum(a * b * ROOTS[(i - j) % 12][k] for i, a in enumerate(v) for j, b in enumerate(v))
        for k in range(4)
    )


def verify_nonspectral_tile():
    """Verify Theorem 1.4 (Section 7): 60-point seed, gap >= 12, and 1200*I_2 self-similar tile."""
    f = (0, 5, 0, 7, 9, 2, 10, 4, 7, 8, 10, 10)
    e0 = {(x, y) for y, x in enumerate(f)}
    b0 = {(x, 0) for x in range(12)}
    b1 = {(x, -x % 12) for x in range(12)}
    b2 = {((3 * c + 4 * a) % 12, (4 * a + 6 * b) % 12) for a, b, c in product(range(3), range(2), range(2))}

    for b in (b0, b1, b2):
        assert len(b) == 12 and len({((x + s) % 12, (y + t) % 12) for x, y in e0 for s, t in b}) == 144

    def crt(x, y, t):
        return ((25 * x + 36 * t) % 60, y % 12)

    F = {crt(x, y, t) for t, b in enumerate((b0, b2, b2, b1, b1)) for x, y in b}
    E = {crt(x, y, 0) for x, y in e0}
    assert (len(F), len(E)) == (60, 12)
    assert len({((x + s) % 60, (y + t) % 12) for x, y in E for s, t in F}) == 720

    min_sq = None
    for u, v in product(range(12), repeat=2):
        masks = [mask12(u * x + v * y for x, y in b) for b in (b0, b1, b2)]
        w = tuple(x + 2 * y + 2 * z for x, y, z in zip(*masks))
        assert (w == ZERO) == all(m == ZERO for m in masks)
        a1 = (5 * u) % 60
        assert w == mask12((a1 // 5) * x + v * y for x, y in F)
        if w != ZERO:
            sq = abs_sq12(w)
            assert sq[1:] == (0, 0, 0) and sq[0] >= 144
            min_sq = sq[0] if min_sq is None else min(min_sq, sq[0])
    assert min_sq == 144

    N = 1200
    k1, k2 = N // 60, N // 12
    FN = {(x + 60 * r, y + 12 * s) for x, y in F for r, s in product(range(k1), range(k2))}
    assert len(FN) == 120000
    seen = bytearray(N * N)
    for x, y in FN:
        for u, v in E:
            idx = ((x + u) % N) * N + ((y + v) % N)
            assert seen[idx] == 0
            seen[idx] = 1
    assert seen.count(1) == N * N == 1440000
    assert Fr(1258 * 1210, 1199**2) < 2 and Fr(70, N) < Fr(1, 2)
    lip_bound = Fr(60 * 2 * 22 * 35, 7 * N)
    assert lip_bound == 11 and lip_bound < 12

    # Positive-definite weak tiling verification on Z_60 x Z_12
    h = Counter(((x - u) % 60, (y - v) % 12) for x, y in E for u, v in E)
    counts = Counter()
    for x, y in F:
        for (u, v), mult_ in h.items():
            counts[(x + u) % 60, (y + v) % 12] += mult_
    assert len(counts) == 720 and set(counts.values()) == {12}
    return {"residues": N * N, "area": len(FN), "min_mask_sq": min_sq, "lip_bound": lip_bound}


def main():
    print("1. 4D irrational self-affine tile:", verify_4d_irrational_example())
    print("2. Graph-directed & path obstructions:", verify_graph_counterexamples())
    print("3. Non-spectral planar self-similar tile:", verify_nonspectral_tile())
    print("All exact certificates verified.")


if __name__ == "__main__":
    main()
