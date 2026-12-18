"""Exact finite certificates for Shiwei Chen's manuscript
"Level-one periodicity of real self-affine tiles in all dimensions".

Python 3.10+ with the standard library. Every group maps directly to a
numbered example, proposition, remark, or identity in the paper.
"""

import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import gcd


if not __debug__:
    raise SystemExit("Refusing to run with -O (assertions disabled).")


EXPECTED = {
    "PROJECTOR4": (49, 1, 2, 6, 2401, 49),
    "LATTICE4": (4, 2401, 14593, 26),
    "CLOCK2": (2, 3, 32768, 1728, 1, 32),
    "RETURN": (2, 32, 2592, 2),
    "GRAPH": (36, 24, 4, 0),
    "EXCEPTION": (3, 5, 7),
    "EMBED": (48, 144, 6912, 20736),
    "MERGE": (12, 4, 20736, 0, Fr(80, 81), Fr(15, 16), 2, 1),
    "CRITICAL": (5, 6, 3, 4),
    "MODP": (4, 16, 144, 3, 3, 0),
}

FIELDS = {
    "PROJECTOR4": "determinant nullity-alpha nullity-beta inverse-powers addresses rows",
    "LATTICE4": "depth words differences possible-neighbors",
    "CLOCK2": "short long row-addresses quotient-paths mass period-hits",
    "RETURN": "starts path-words addresses duration-gcd",
    "GRAPH": "first-cells second-cells minimum-spacing common-solutions",
    "EXCEPTION": "radix cells minimum-spacing",
    "EMBED": "vertices outgoing maps disjoint-cells",
    "MERGE": "digits depth addresses pair-e1 pair-2e1 pair-2e3 circles images",
    "CRITICAL": "determinant digits cells minimum-spacing",
    "MODP": "period residues lifted-sites tiling-primes relation-primes repeated-residue-solutions",
}


def add(v, w):
    return tuple(a + b for a, b in zip(v, w, strict=True))


def sub(v, w):
    return tuple(a - b for a, b in zip(v, w, strict=True))


def mv(matrix, v):
    return tuple(sum(a * b for a, b in zip(row, v, strict=True)) for row in matrix)


def det(matrix):
    if not matrix:
        return 1
    return sum((-1) ** k * a *
               det(tuple(row[:k] + row[k+1:] for row in matrix[1:]))
               for k, a in enumerate(matrix[0]))


def addresses(matrix, digits, depth):
    points = {(0,) * len(matrix)}
    for _ in range(depth):
        expanded = {mv(matrix, p) for p in points}
        points = {add(q, digit) for q in expanded for digit in digits}
        assert len(points) == len(expanded) * len(digits)
    return points


def complete_residues(matrix, digits):
    # Exact congruence signature via Cramer's rule.
    modulus = abs(det(matrix))
    assert modulus == len(digits)
    columns = tuple(zip(*matrix))
    signatures = {
        tuple(det(columns[:j] + (d,) + columns[j+1:]) % modulus
              for j in range(len(matrix))) for d in digits
    }
    assert len(signatures) == modulus



@dataclass(frozen=True)
class Quad:
    """a + b sqrt(2), with exact rational coefficients."""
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
        return Quad(self.a * z.a + 2 * self.b * z.b,
                    self.a * z.b + self.b * z.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = quad(other)
        norm = z.a * z.a - 2 * z.b * z.b
        assert norm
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
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def mat_scale(c, a):
    return tuple(tuple(c * x for x in row) for row in a)


def mat_add(a, b):
    return tuple(tuple(x + y for x, y in zip(r, s)) for r, s in zip(a, b))


def ident(n):
    return tuple(tuple(int(x == y) for x in range(n)) for y in range(n))


def mat_power(a, n):
    v = ident(len(a))
    for _ in range(n):
        v = mat_mul(v, a)
    return v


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
        pivot = rows[rank][j]
        rows[rank] = [x / pivot for x in rows[rank]]
        for k in range(rank + 1, len(rows)):
            rows[k] = [x - rows[k][j] * y for x, y in zip(rows[k], rows[rank])]
        rank += 1
    return rank


def projector(results):
    """Example 6.1, including all depth-two addressed sums in four dimensions."""
    alpha, beta = Quad(3, 1), Quad(3, -1)
    for z in (alpha, beta):
        assert z * z - 6 * z + 7 == Z and (z - 1).nonnegative()
    p = mat_scale(Quad(1) / (alpha - beta), mat_add(C, mat_scale(-beta, I2)))
    assert mat_mul(p, p) == p and mat_mul(C, p) == mat_mul(p, C) == mat_scale(alpha, p)
    assert any(x.b != 0 for r in p for x in r)
    assert p[1][0] == Quad(0, Fr(1, 4))  # 1/(2 sqrt(2))
    assert det(C) == 7 and (beta - 1) != Z and (alpha - 1) != Z
    complete_residues(C, tuple((i, 0) for i in range(7)))
    a = block_upper(C, p)
    assert det(a) == Quad(49)
    nullities = [4 - exact_rank(mat_add(a, mat_scale(-z, ident(4)))) for z in (alpha, beta)]
    assert nullities == [1, 2]
    cinv = mat_scale(Fr(1, 7), ((6, 7), (-1, 0)))
    assert mat_mul(C, cinv) == I2
    for j in range(1, 7):
        cj = mat_power(cinv, j)
        inverse = block_upper(cj, mat_scale(-j, mat_mul(mat_power(cinv, j + 1), p)))
        assert mat_mul(mat_power(a, j), inverse) == mat_scale(Quad(1), ident(4))
    inverse_count = j
    # All actual depth-two addresses in E7 x E7. Subtract each lower
    # address's common shear to recover the very same upper block.
    blocks = defaultdict(set)
    for x, y, u, v in product(range(7), repeat=4):
        blocks[y, v].add((x + p[0][0] * v, u + p[1][0] * v))
    plain = set(product(map(Quad, range(7)), repeat=2))
    assert len(blocks) == 49
    for (_, v), row in blocks.items():
        assert len(row) == 49
        assert {(x - p[0][0] * v, u - p[1][0] * v) for x, u in row} == plain
    results["PROJECTOR4"] = (
        det(C)**2, *nullities, inverse_count, sum(map(len, blocks.values())), len(blocks)
    )


def lattice(results):
    # Necessary inequalities for (U-U) cap Z^2, tested with both embeddings.
    candidates = set()
    for x, y in product(range(-19, 20), range(-4, 5)):
        if all((Quad(6, -3 * b) + s * (x + Quad(3, b) * y)).nonnegative()
               for s, b in product((-1, 1), repeat=2)):
            candidates.add((x, y))
    assert len(candidates) == 27
    assert (Quad(12) - 8 * Quad(0, 1)).nonnegative()
    assert not (Quad(12) - 10 * Quad(0, 1)).nonnegative()
    columns = [tuple(r[0] for r in mat_power(C, j)) for j in range(4)]

    assert columns == [(1, 0), (0, 1), (-7, 6), (-42, 29)]
    assert (Quad(2) - Quad(6, -3)).nonnegative() and Quad(6, -3) != Quad(2)
    assert not (Quad(3, 1) - Fr(9, 2)).nonnegative()

    def value(d):
        return tuple(sum(t * v[j] for t, v in zip(d, columns)) for j in range(2))

    words = {value(d) for d in product(range(7), repeat=4)}
    differences = {value(d) for d in product(range(-6, 7), repeat=4)}
    assert len(words) == 2401 and len(differences) == 14593
    assert candidates <= differences
    for x, y in candidates:
        if y < 0:
            x, y = -x, -y
        ds = ((x, y, 0, 0) if y < 2 else
              (x + 7, -4, 1, 0) if y == 2 else
              (x + 14, y - 5, -4, 1))
        assert max(map(abs, ds)) <= 6 and value(ds) == (x, y)
        assert value([max(z, 0) for z in ds]) in words
        assert value([max(-z, 0) for z in ds]) in words
    assert (0, 0) in candidates
    results["LATTICE4"] = (len(columns), len(words), len(differences), len(candidates)-1)


def clock(results, mutate):
    # Low-first row words with all 32 choices of signs.
    def xdigits(s):
        return (0, 1, 8 * s, 8 * s + 1)

    row_count = period_hits = 0
    for signs in product((1, 3), repeat=5):
        words = {sum((4**j) * d for j, d in enumerate(ds))
                 for ds in product(*(xdigits(s) for s in signs))}
        assert len(words) == 4**5
        row_count += len(words)
    for s in (1, 3):
        assert sorted(t % 4 for t in (0, 1, 2*s, 2*s+1)) == list(range(4))
    # An arbitrary integer fiber representative in the inner fundamental domain
    # shifts both copies by the same residue. Every residue must be covered.
    centers = (0, 2 if mutate else 1)
    for s, h in product((1, 3), range(4)):
        hits = Counter((h + offset + t) % 4 for offset in (0, 2*s) for t in centers)
        assert all(hits[a] == 1 for a in range(4)), (
            "CLOCK2 level-one residue cover", s, h, centers, sorted(hits.items()))
        period_hits += sum(hits.values())
    # Test the rescaled shift of (sqrt(2)y,y) by two independent formulas.
    root = Quad(0, 1)
    A = ((4, root), (0, 2))
    inverse_a = ((Fr(1, 4), -root * Fr(1, 8)), (0, Fr(1, 2)))
    assert mat_mul(A, inverse_a) == ((Quad(1), Z), (0, Quad(1)))
    for t in range(1, 10):
        mat = mat_power(inverse_a, t)
        assert mat[0][1] == root * (Fr(1, 4**t) - Fr(1, 2**t)) * Fr(1, 2)
        assert mat[0][0] * root + mat[0][1] == root * (3 * Fr(1, 4**t) - Fr(1, 2**t)) * Fr(1, 2)
    weights = {2: Fr(1, 3), 3: Fr(2, 3)}
    total = Fr(0)
    paths = 0
    for ks in product((2, 3), repeat=3):
        m = 2**sum(ks)
        quot = set()
        for ys in product(*(range(2**k) for k in ks)):
            z, prob = 0, Fr(1)
            for y, k in zip(ys, ks):
                z = (z << k) + y
                prob *= weights[k] / (2**k)
            quot.add(z)
            total += prob
            paths += 1
        assert quot == set(range(m))
    assert paths == 1728 and total == 1
    results["CLOCK2"] = (*sorted(weights), row_count, paths, total, period_hits)


def graph(results):
    # Externally sampled path system. The clocks are the original single
    # edge and its two-step return. K0=[0,2], K1=[0,1] + {0,2}.
    shapes = ((0, 1), (0, 2))
    low = ((0, 1), (0, 4))
    ret = 0
    for i in range(2):
        j = 1 - i
        assert sorted(t + c for t in low[i] for c in shapes[j]) == sorted(
            2 * x + a for x in shapes[i] for a in range(2))
        d2 = [b + 2*a for a in low[i] for b in low[j]]
        assert sorted(t + c for t in d2 for c in shapes[i]) == sorted(
            4 * x + a for x in shapes[i] for a in range(4))
        ret += len(d2)
    assert ret == 8
    # All four-step transition words, allowing self loops of duration two.
    count = path_count = duration_gcd = 0
    for i, clocks in product(range(2), product((1, 2), repeat=4)):
        start, t, words = i, 0, {0}
        for k in clocks:
            digits = low[i] if k == 1 else [b+2*a for a in low[i] for b in low[1-i]]
            words = {(2**k) * w + d for w in words for d in digits}
            t += k
            i = (i+k) % 2
        assert len(words) == 2**t
        assert {w+c for w in words for c in shapes[i]} == {
            (2**t)*x + v for x in shapes[start] for v in range(2**t)}
        count += len(words)
        path_count += 1
        if i == start:
            duration_gcd = gcd(duration_gcd, t)
    # Each cross edge changes parity, and the two-step return is available.
    assert duration_gcd == 2 and ret == 8
    assert count == 2592
    results["RETURN"] = (len(shapes), path_count, count, duration_gcd)

    def primitive(tiles, sub):
        for tile in tiles:
            expected = Counter(6*x + r for x in tile for r in range(6))
            actual = Counter(6*x + t + y for x in tile for j, t in sub for y in tiles[j])
            assert actual == expected and set(actual.values()) == {1}
            assert len(tile) * len(sub) == 6
        return sum(6 * len(tile) for tile in tiles)

    bad = ((0, 1, 3), (0, 2, 3))
    cells1 = primitive(bad, ((0, 0), (1, 2)))
    assert cells1 == 36
    for tile in bad:
        assert {u-v for u in tile for v in tile} == set(range(-3, 4))
        spacing = 1 + max(u-v for u in tile for v in tile)
        assert len(tile) < 4 and Fr(1, len(tile)) > Fr(1, spacing)
    cells2 = primitive(shapes, ((0, 0), (1, 2), (1, 3)))
    assert cells2 == 24
    for tile, t in zip(shapes, ((0, 2), (0, 1))):
        assert sorted((u+v) % 4 for u in tile for v in t) == list(range(4))
    solutions = sum(x+y == y+z == x+z == 1 for x, y, z in product(range(2), repeat=3))
    assert solutions == 0
    results["GRAPH"] = (cells1, cells2, spacing, solutions)

    ternary = ((0, 1, 5), (0, 2, 4))
    for tile in ternary:
        assert sorted(a % 3 for a in tile) == [0, 1, 2]
    s = {a + j for a in ternary[0] for j in (0, 1)}
    assert s == {0, 1, 2, 5, 6}
    assert {u-v for u in s for v in s} == set(range(-6, 7))
    assert len(s) < 7
    spacing = 1 + max(u-v for u in s for v in s)
    assert Fr(1, len(s)) > Fr(1, spacing)
    results["EXCEPTION"] = (len(ternary[0]), len(s), spacing)


def embedding(results):
    N, m, step = 12, 3, 4
    f = {(0, 0), (1, 0), (0, 1)}
    parts = [{(x+j*step, y) for x, y in f} for j in range(m)]
    cube = set(product(range(N), repeat=2))
    rest = sorted(cube - set.union(*parts))
    groups = [[p for p in rest if p[0] % m == i] for i in range(m)]
    assert [len(g) for g in groups] == [45] * m
    for triplet in zip(*groups):
        assert {x % m for x, _ in triplet} == set(range(m))
        parts.append(set(triplet))
    assert len(parts) == 48 and set.union(*parts) == cube
    origins = [min(p) for p in parts]
    bodies = [{(x-u, y-v) for x, y in p} for p, (u, v) in zip(parts, origins)]
    count = maps = 0
    for body in bodies:
        expected = Counter((N*x + r, N*y + s) for x, y in body for r, s in cube)
        shifts = {(N*x + u, N*y + v): j for x, y in body for j, (u, v) in enumerate(origins)}
        assert len(shifts) == 144 and Counter(shifts.values()) == Counter({j:m for j in range(48)})
        actual = Counter((x+u, y+v) for (x, y), j in shifts.items() for u, v in bodies[j])
        assert expected == actual and set(actual.values()) == {1}
        count += len(actual)
        maps += len(shifts)
    assert count == 20736
    results["EMBED"] = (len(parts), len(shifts), maps, count)



def merge():
    """Remark 3.2. Check the pair counts and the two restrictions of the mask."""
    matrix = ((3, 0, 0), (0, 2, 0), (0, 0, 2))
    digits = tuple((2*r+s, s, 2*t)
                   for r, s, t in product(range(3), range(2), range(2)))
    assert det(matrix) == len(digits)
    for n in range(1, 5):
        points = addresses(matrix, digits, n)
        assert len(points) == 12**n
        ratios = tuple(
            Fr(sum(add(u, v) in points for u in points), len(points))
            for v in ((1, 0, 0), (2, 0, 0), (0, 0, 2))
        )
        assert ratios == (0, 1 - Fr(1, 3**n), 1 - Fr(1, 2**n))
    # Keep the free coordinate as an indeterminate. At fixed x,z the
    # coefficients of 1 and exp(2 pi i y) are exact integer signs.
    circles = {(1, 0), (1, 1)}  # twice the fixed coordinates modulo two
    images = set()
    for x, z in circles:
        coefficients = Counter()
        for u, v, w in digits:
            coefficients[v] += (-1)**(x*u + z*w)
        assert dict(coefficients) == {0: 6, 1: -6}
        images.add((3*x % 2, 2*z % 2))
    assert images == {(1, 0)}
    return len(digits), n, len(points), *ratios, len(circles), len(images)


def critical():
    """The six-digit obstruction to dropping criticality from Corollary 5.1."""
    radix, cells = 5, (0, 1, 3)
    digits = {radix*x + b for x in cells for b in (0, 1)}
    actual = Counter(t+x for t in digits for x in cells)
    target = {radix*x + i for x in cells for i in range(radix)}
    assert set(actual) == target and max(actual.values()) == 2
    assert len(digits) > radix and sum(actual.values()) == 18
    diffs = {x-y for x in cells for y in cells}
    assert diffs == set(range(-3, 4))
    spacing = max(diffs) + 1
    assert Fr(1, spacing) < Fr(1, len(cells))
    return radix, len(digits), len(cells), spacing


def mod_p():
    """Lift a period-four factorization and test the two prime dilations."""
    period = 4
    fiber = ((0, 0), (6, 0))
    centers = set(product(range(2), range(period)))
    assert len({(x % period, y % period) for x, y in fiber}) == len(fiber)
    counts = Counter(((x+a) % period, (y+b) % period)
                     for x, y in fiber for a, b in centers)
    assert counts == Counter(product(range(period), repeat=2))
    lifted = 0
    for u, v in product(range(-6, 6), repeat=2):
        hits = sum(((u-x) % period, (v-y) % period) in centers for x, y in fiber)
        assert hits == counts[u % period, v % period] == 1
        lifted += 1

    # Reducing the two entries of (0,4) to a set would conceal a repetition.
    false_solutions = sum(
        all(sum(a[(x-y) % period] for y in (0, 4)) == 1 for x in range(period))
        for a in product((0, 1), repeat=period)
    )
    assert false_solutions == 0

    def shift_power(coefficients, exponent):
        current = [1, 0, 0, 0]
        for _ in range(exponent):
            current = [sum(c * current[(x-i) % period] for i, c in enumerate(coefficients))
                       for x in range(period)]
        return current

    # Shift by 2 and by -2 coincide modulo 4. The second operator is
    # (1-X)(1+X^2), the difference of two translates of the first.
    def apply(coefficients):
        a = (1, 1, 0, 0)
        return [sum(c * a[(x+i) % period] for i, c in enumerate(coefficients))
                for x in range(period)]

    primes = ((3, 5, 7), (5, 7, 11))
    for coefficients, rhs, tests in zip(((1, 0, 1, 0), (1, -1, 1, -1)),
                                        (1, 0), primes, strict=True):
        bound = sum(map(abs, coefficients))
        assert apply(coefficients) == [rhs] * period
        for p in tests:
            assert p > bound and all(p % i for i in range(2, p))
            expanded = shift_power(coefficients, p)
            dilated = [0]*period
            for i, value in enumerate(coefficients):
                dilated[(p*i) % period] += value
            assert all((a-b) % p == 0 for a, b in zip(expanded, dilated))
            assert apply(expanded) == [rhs * 2**(p-1)] * period
            assert apply(dilated) == [rhs] * period
    return period, len(counts), lifted, *map(len, primes), false_solutions


def main():
    if sys.argv[1:] not in ([], ["--mutate"]):
        print("usage: python -B verify_certificates.py [--mutate]", file=sys.stderr)
        return 2

    results = {}
    projector(results)
    lattice(results)
    clock(results, sys.argv[1:] == ["--mutate"])
    graph(results)
    embedding(results)
    results["MERGE"] = merge()
    results["CRITICAL"] = critical()
    results["MODP"] = mod_p()

    assert tuple(results) == tuple(EXPECTED) == tuple(FIELDS)
    assert results == EXPECTED, {
        key: (results[key], expected)
        for key, expected in EXPECTED.items() if results[key] != expected
    }
    lines = []
    for case, values in results.items():
        pairs = zip(FIELDS[case].split(), values, strict=True)
        lines.append(case + " " + " ".join(f"{name}={value}" for name, value in pairs))
    print(*lines, sep="\n")
    print("PASS", len(results), "exact finite certificate groups")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
