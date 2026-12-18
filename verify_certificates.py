"""Exact finite certificates for Shiwei Chen's manuscript
"Level-one periodicity of real self-affine tiles in all dimensions".

Python 3.10+ with the standard library. Each row of EXPECTED lists the
decisive values in the order named by FIELDS. Finite calculations only.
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
    "SWITCH3": (15552, 466560, 30, 15),
    "COVER3": (1728, 864, 12),
    "PLANE3": (13824, 64, 216, 108, 2),
    "INACTIVE3": (28, 6, 3, Fr(3, 4)),
    "REPEAT3": (4096, 2048, 2, 0),
    "IRR3": (216, 36, 8),
    "IRR4": (5832, 324, 8),
    "RAWLINE3": (4096, 176, 256, 2, 4),
    "CONTENT": (6, 6, 0),
    "COLLISION": (9, 9, 5, 8),
    "PROJECTOR4": (49, 1, 2, 6, 2401, 49),
    "LATTICE4": (4, 2401, 14593, 26),
    "CLOCK2": (2, 3, 32768, 1728, 1, 32),
    "RETURN": (2, 32, 2592, 2),
    "GRAPH": (36, 24, 4, 0),
    "EXCEPTION": (3, 5, 7),
    "EMBED": (48, 144, 6912, 20736),
    "ROWS": (20736, 256, 1, 2, 2, 0),
    "MASS": (14, 1, 2, Fr(1, 2)),
    "MERGE": (12, 4, 20736, 0, Fr(80, 81), Fr(15, 16), 2, 1),
    "CRITICAL": (5, 6, 3, 4),
    "MODP": (4, 16, 144, 3, 3, 0),
    "SEED": (3, 6, 60, 12, 720),
    "GAP": (144, 144, 0),
    "WINDOW": (20, 100, 1440000, 120000, 2000, 60, 12, 11),
    "WEAK": (12, 12, 720),
}

FIELDS = {
    "SWITCH3": "columns residue-hits volume covering-level",
    "COVER3": "sites occupied digit-residues",
    "PLANE3": "addresses rows row-size occupied-residues multiplicity",
    "INACTIVE3": "digits rows active mass-factor",
    "REPEAT3": "addresses classes lift-at-zero lift-at-quarter-step",
    "IRR3": "addresses blocked residues",
    "IRR4": "addresses blocked residues",
    "RAWLINE3": "addresses projections columns length-at-half length-at-three-halves",
    "CONTENT": "products order-at-prime order-at-conjugate",
    "COLLISION": "first second mixed binary-words",
    "PROJECTOR4": "determinant nullity-alpha nullity-beta inverse-powers addresses rows",
    "LATTICE4": "depth words differences possible-neighbors",
    "CLOCK2": "short long row-addresses quotient-paths mass period-hits",
    "RETURN": "starts path-words addresses duration-gcd",
    "GRAPH": "first-cells second-cells minimum-spacing common-solutions",
    "EXCEPTION": "radix cells minimum-spacing",
    "EMBED": "vertices outgoing maps disjoint-cells",
    "ROWS": "addresses rows kernel-loss residue-multiplicity lift-at-zero lift-at-quarter-step",
    "MASS": "residues active quotient-order mass-factor",
    "MERGE": "digits depth addresses pair-e1 pair-2e1 pair-2e3 circles images",
    "CRITICAL": "determinant digits cells minimum-spacing",
    "MODP": "period residues lifted-sites tiling-primes relation-primes repeated-residue-solutions",
    "SEED": "factorizations quotient-fibers tile complement crt-sites",
    "GAP": "grid-masks min-square parity-solutions",
    "WINDOW": "k1 k2 residues offsets bins first-selection second-selection strict-error-bound",
    "WEAK": "orthogonal-characters numerator sites",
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


A = ((6, 1, -1), (0, 2, 0), (0, 1, 2))
D = tuple((5 * (a + 18 * (1 + 2 * j) * b), i, 3 * j)
          for i, j, b, a in product(range(2), range(2), range(2), range(3)))
X = (0, 5, 10)  # representatives modulo 30
R_X = {0, 4, 5}  # representatives modulo 6 before the shear


def switch3():
    assert det(A) == len(set(D)) == len(D) == 24
    assert (0, 1, 0) in D and (5, 0, 0) in D
    u = sub(mv(A, (0, 1, 0)), (0, 2, 0))
    assert u == (1, 0, 1) and sub(mv(A, u), add(u, u)) == (3, 0, 0)
    for s in (1, 3):
        assert {(a + 3 * s * b) % 6 for a, b in product(range(3), range(2))} == set(range(6))

    # An actual essential column. y in (0,2^-10), z in (0,2^-9)
    # imply at least 8 initial quotient digits with j=0.
    shift_yz = Fr(12, 2**11)
    assert (Fr(1, 2**9) + shift_yz) / 3 < Fr(1, 2**8)
    shear = Fr(3, 1024 * 6) + Fr(7, 1024 * 36) + Fr(4, 5 * 36)
    assert shear < Fr(1, 32) and shear + Fr(6, 36) < Fr(1, 4)
    column = tuple(range(5)) + tuple(range(15, 20))
    hits = sum((10 - x) % 30 in X for x in column)
    assert hits == 1, f"SWITCH3: essential column at n_x=10 has {hits} centers, expected 1"

    # Exhaust independent offsets, including columns with arbitrary shear.
    columns = 0
    tests = 0
    for s in (1, 3):
        for offsets in product(range(6), repeat=5):
            base = [a + 5 * offsets[a] for a in range(5)]
            col = base + [v + 15 * s for v in base]
            counts = Counter((v + t) % 30 for v in col for t in X)
            assert counts == Counter(range(30))
            cover = Counter((v + t) % 6 for v in col for t in R_X)
            assert cover == Counter({j: 5 for j in range(6)})
            columns += 1
            tests += sum(counts.values())

    # Each quotient fiber has three consecutive z values.
    for start in range(-4, 5):
        for nz in range(3):
            assert sum((nz - z) % 3 == 0 for z in range(start, start + 3)) == 1
    return columns, tests, 3 * len(column), 3 * cover[0]


def shear_offset(y, z):
    v = y // 2
    j = (z - v) % 2
    w = (z - v - 3 * j) // 2
    return v - w


def in_cover(x, y, z):
    return (x - shear_offset(y, z)) % 6 in R_X


def parents(point):
    x, y, z = point
    for dx, dy, dz in D:
        if (y - dy) % 2:
            continue
        v = (y - dy) // 2
        if (z - dz - v) % 2:
            continue
        w = (z - dz - v) // 2
        if (x - dx - v + w) % 6:
            continue
        u = (x - dx - v + w) // 6
        assert add((dx, dy, dz), mv(A, (u, v, w))) == point
        yield (u, v, w)


def cover3():
    # R is periodic with the displayed rectangular periods. A R + D
    # is checked by the two explicit parents, whose x difference is 3 mod 6.
    checked = occupied = 0
    for point in product(range(6), range(24), range(12)):
        lifts = list(parents(point))
        expected = int(in_cover(*point))
        assert len(lifts) == 2 * expected
        assert sum(in_cover(*p) for p in lifts) == expected
        if lifts:
            assert (lifts[0][0] - lifts[1][0]) % 6 == 3
            assert lifts[0][1:] == lifts[1][1:]
        checked += 1
        occupied += expected
    for y, z in product(range(24), range(0, 12, 3)):
        a = shear_offset(y, z)
        assert (shear_offset(y+24, z) - a) % 6 == 0
        assert (shear_offset(y, z+12) - a) % 6 == 0
        for extra in (0, 6):
            assert all(in_cover(t + a + extra, y, z) for t in X)
    assert set(X).isdisjoint({(x + 6) % 30 for x in X})
    # A Z^3 signatures for these digits.
    residues = {(x % 6, y, z) for x, y, z in D}
    assert all(sum((x % 6, y, z) == r for x, y, z in D) == 2 for r in residues)
    return checked, occupied, len(residues)


def plane3():
    depth = 3
    points = addresses(A, D, depth)
    rows = defaultdict(list)
    for x, y, z in points:
        rows[y, z].append(x)
    assert len(rows) == 4 ** depth
    assert len({x % 5 for x, _, _ in points}) > 1
    mod = 2 ** depth
    congruences = {(y % mod, (z - (y // mod) * depth * (mod // 2)) % mod)
                   for y, z in rows}
    assert len(congruences) == len(rows)
    q = 6 ** depth
    for row in rows.values():
        assert len(row) == q and len({x % 5 for x in row}) == 1
        # The twist at alpha=1/5 is constant on an exact row.
        hist = Counter(x % q for x in row)
        assert len(hist) == q // 2 and set(hist.values()) == {2}
        assert all(hist[a] == hist[a % 6] for a in range(q))
        assert len({hist[a] for a in range(6)}) == 2  # s=0 would fail
    # Every possible maximum of the z factor leaves the maximum set.
    for z in (Fr(r, 3) for r in range(3)):
        assert (3 * (2 * z - Fr(1, 5))) % 1 != 0
    return len(points), len(rows), q, len(hist), max(hist.values())


def inactive3():
    matrix = ((7, 0, 0), (0, 2, 0), (0, 0, 2))
    rows = {p: tuple(6 * i for i in range(7)) for p in ((0, 0), (0, 1), (1, 0))}
    rows.update({(1, 1): (0, 15), (3, 1): (30, 3), (1, 3): (18, 26, 34)})
    digits = tuple((x, *p) for p, row in rows.items() for x in row)
    complete_residues(matrix, digits)
    # Basis 1, e(1/6) with z^2=z-1.
    roots = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    active = []
    for p, row in rows.items():
        val = tuple(map(sum, zip(*(roots[x % 6] for x in row))))
        assert val in {(7, 0), (0, 0)}
        if val != (0, 0):
            active.append(p)
    assert len({(y % 2, z % 2) for y, z in active}) == len(active)
    return len(digits), len(rows), len(active), Fr(len(active), 4)


def repeat3():
    # Y = {0,1,8,9} x {0,1}, F = diag(4,2). Track all shear signs
    # from the matrix with first row (3,1,1) at alpha=1/2.
    projected = tuple(product((0, 1, 8, 9), range(2)))
    points = {(0, 0, 0)}
    depth = 4
    for _ in range(depth):
        points = {((3 * h + y + z) % 2, i + 4 * y, j + 2 * z)
                  for h, y, z in points for i, j in projected}
    assert len({(y, z) for _, y, z in points}) == 8 ** depth
    classes = defaultdict(list)
    for h, y, z in points:
        classes[y % (4 ** depth), z % (2 ** depth)].append((h, y, z))
    maxima = minima = 0
    for pair in classes.values():
        (h, y, z), (hh, yy, zz) = sorted(pair)
        assert h == hh and z == zz and yy - y == 2 * 4 ** depth
        maxima += ((-1) ** h + (-1) ** hh) ** 2
        # At eta_y = 1 / (4 * 4^n), the relative phase is -1.
        assert Fr(yy - y, 4 * 4 ** depth) == Fr(1, 2)
        minima += ((-1) ** h - (-1) ** hh) ** 2
    assert Counter((v+t) % 4 for v in (0, 2) for t in (0, 1)) == Counter(range(4))
    assert Counter((v+t) % 8 for v in range(8) for t in (0,)) == Counter(range(8))
    return len(points), len(classes), Fr(maxima, len(points)), Fr(minima, len(points))


F = ((0, -2), (1, 1))


def norm(x, y):
    return x * x + x * y + 2 * y * y


def irr(dimension):
    # Each step must reduce the integral norm on this box.
    complete_residues(F, ((0, 0), (1, 0)))
    for v in product(range(-8, 9), repeat=2):
        while v != (0, 0):
            x, y = v
            delta = 0 if x % 2 == 0 else (1 if 2*x + y >= 0 else -1)
            t = (x - delta) // 2
            reduced = (y + t, -t)
            assert add(mv(F, reduced), (delta, 0)) == v
            assert norm(*reduced) < norm(*v)
            v = reduced

    a3 = ((3, 3, 1), (0, 0, -2), (0, 1, 1))
    d3 = tuple((8 * a, h, 0) for h in range(2)
               for a in ((0, 1, 2) if h == 0 else (0, 1, 5)))
    if dimension == 3:
        matrix, digits = a3, d3
    else:
        matrix = ((3, 1, 1, -2),) + tuple((0, *row) for row in a3)
        digits = tuple((t, *p) for t in range(3) for p in d3)
    complete_residues(matrix, digits)
    block = addresses(matrix, digits, 2)
    points = addresses(matrix, digits, 3)
    row_counts = Counter(p[-2:] for p in block)
    assert len(row_counts) == 4 and set(row_counts.values()) == {3 ** (2*(dimension-2))}
    # Each row has one shear residue modulo eight. Different rows can share it.
    phases = defaultdict(set)
    for p in points:
        phases[p[-2:]].add(p[-3] % 8)
    assert len(phases) == 8 and all(len(vals) == 1 for vals in phases.values())
    assert Counter(next(iter(v)) for v in phases.values()) == Counter({0: 2, 2: 2, 3: 2, 5: 2})
    # Fixed after blocking twice, never a three-step maximal mask path.
    for alpha in (Fr(1, 8), Fr(3, 8)):
        assert (9 * alpha - alpha) % 1 == 0 and (3 * alpha - alpha) % 1
        eta = (0, -3 * alpha)
        lifted = add(mv(tuple(zip(*F)), eta), (3 * alpha, alpha))
        assert lifted[0] == 0
        assert (3 * (3 * alpha) + lifted[1]) % 1 != 0
    assert {(8 * t) % 3 for t in (0, 1, 5)} == {0, 1, 2}
    # Each section supplies one point per vertical residue, with arbitrary
    # independent integer shifts in the first coordinate in dimension 4.
    for shift in range(8):
        representatives = [(shift + a + 8 * (a % 3)) % 8 for a in range(8)]
        counts = Counter((x - t) % 8 for x in representatives for t in (0,))
        assert counts == Counter(range(8))
    return len(points), len(block), len(counts)


def rawline3():
    matrix = ((4, 0, 0), (0, 2, 0), (0, 0, 2))
    digits = tuple((4*(i+8*b), j+2*i, k)
                   for i, j, k, b in product(range(2), repeat=4))
    points = addresses(matrix, digits, 3)
    quotient = {p[1:] for p in points}
    assert quotient == set(product(range(3 * (2**3 - 1) + 1), range(2**3)))
    assert len(quotient) > 4**3
    columns = 0
    for offsets in product(range(4), repeat=4):
        fiber_x = [j + 4 * offsets[j] + gap for j in range(4) for gap in (0, 8)]
        assert Counter((u+t) % 16 for u in fiber_x for t in (0, 4)) == Counter(range(16))
        columns += 1

    def length(y):
        return 4 * (min(2, y) - max(0, y-1))

    return len(points), len(quotient), columns, length(Fr(1, 2)), length(Fr(3, 2))


# Z[zeta_3] in basis (1,z), z^2=-1-z.
ONE = (1, 0)
ZETA = (0, 1)
ZERO = (0, 0)


def mul(a, b):
    x, y = a
    u, v = b
    return x*u - y*v, x*v + y*u - y*v


def conjugate(a):
    return a[0] - a[1], -a[1]


def order_at(value, pi):
    assert value != ZERO and mul(pi, conjugate(pi)) == (7, 0)
    n = 0
    while True:
        x, y = mul(value, conjugate(pi))
        if x % 7 or y % 7:
            return n
        value = x // 7, y // 7
        n += 1


def content():
    # A split prime, genuine twists, and cancellation in the X^2 coefficient.
    pi = (3, 1)
    roots = ONE, ZETA, mul(ZETA, ZETA)
    assert mul(ZETA, roots[2]) == ONE
    f = (pi, pi, mul(pi, (0, -1)))
    poly = {0: ONE}
    for j in range(6):
        temp = defaultdict(lambda: ZERO)
        for k, coeff in poly.items():
            for a, c in enumerate(f):
                exponent = k + (2 ** j) * a
                twist = roots[((2 ** j - 1) * a) % 3]
                temp[exponent] = add(temp[exponent], mul(coeff, mul(twist, c)))
        poly = {k: c for k, c in temp.items() if c != ZERO}
        if j == 1:
            assert temp[2] == ZERO
        low = min(order_at(c, pi) for c in poly.values())
        other = min(order_at(c, conjugate(pi)) for c in poly.values())
        assert low == j + 1 and other == 0
    return j + 1, low, other


def collision():
    # The two lists give intervals individually, but mixing breaks injectivity.
    a, b = (0, 3, 6), (0, 1, 2)
    both = [x + 3*y for x in a for y in b]
    assert both.count(3) == 2
    sizes = tuple(len({x + 3*y for x in u for y in v})
                  for u, v in ((a, a), (b, b), (a, b)))
    # The lists {0,1} and {0,3} have full binary residues on
    # every word. Their two constant histories have lengths 1 and 3.
    words = 0
    for word in product((1, 3), repeat=3):
        sums = {sum((2 ** j) * a * u for j, (a, u) in enumerate(zip(word, bits)))
                for bits in product(range(2), repeat=3)}
        assert {u % 8 for u in sums} == set(range(8))
        words += 1
    assert len({u + 3*v for u, v in product((0, 1, 3), repeat=2)}) == 8
    return (*sizes, words)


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


# Cyclotomic arithmetic in Z[zeta_12], reduced by X^4 - X^2 + 1.
def mono_table():
    out = [(1, 0, 0, 0)]
    for _ in range(12):
        a, b, c, d = out[-1]
        out.append((-d, a, b+d, c))
    assert out[0] == out[12] and len(set(out[:12])) == 12
    return out[:12]


ROOTS = mono_table()
ZERO12 = (0, 0, 0, 0)


def mask12(exponents):
    coeff = [0] * 4
    for k in exponents:
        for j, v in enumerate(ROOTS[k % 12]):
            coeff[j] += v
    return tuple(coeff)


def norm12(v):
    # Multiplication by complex conjugate, not the absolute field norm.
    return tuple(sum(a*b*ROOTS[(i-j) % 12][k]
                     for i, a in enumerate(v) for j, b in enumerate(v))
                 for k in range(4))


def rows(results):
    # B=((3,1),(0,4)), C=3, Q=3, active phase 1/2. Delay by
    # one place in both coordinates. Each quotient residue is repeated.
    addresses = {(0, 0)}
    for n in range(1, 5):
        addresses = {(3*x + y + a, 4*y + b)
                     for x, y in addresses for a in (0, 6, 12) for b in (0, 1, 8, 9)}
        assert len(addresses) == 12**n
        split = defaultdict(list)
        for x, y in addresses:
            split[y].append(x)
        assert len(split) == 4**n
        residue_rows = defaultdict(list)
        for y, xs in split.items():
            assert len(xs) == 3**n and len({x % 2 for x in xs}) == 1
            eps = (-1)**xs[0]
            hist = Counter(x % (3**n) for x in xs)
            assert len(hist) == 3**(n-1) and set(hist.values()) == {3}
            assert len({x % 3 for x in hist}) == 1
            residue_rows[y % (4**n)].append((y, eps))
        assert len(residue_rows) == (4**n)//2
        at_zero = at_half = 0
        for pair in residue_rows.values():
            (y, a), (z, b) = sorted(pair)
            assert z-y == 2 * 4**n and a == b
            # eta=1/4^(n+1) gives opposite phases in each pair.
            assert Fr(z-y, 4**(n+1)) == Fr(1, 2)
            at_zero += (a+b)**2
            at_half += (a-b)**2
        assert (Fr(at_zero, 4**n), Fr(at_half, 4**n)) == (2, 0)
    # The full histogram varies, while classes modulo 3 have constant counts.
    assert all(hist[t] == hist[t % 3] for t in range(3**n))
    assert len(set(hist[t] for t in range(3))) > 1
    loss = next(s for s in range(n+1)
                if all(hist[t] == hist[t % (3**s)] for t in range(3**n)))
    results["ROWS"] = (
        len(addresses), len(split), loss, len(pair), Fr(at_zero, 4**n), Fr(at_half, 4**n)
    )

    # A row dichotomy without positive component mass does not suffice.
    data = {0: tuple(6*x for x in range(7)), 1: (0, 15), 3: (30, 3), 5: (18, 26, 34)}
    assert len({(x % 7, y % 2) for y, xs in data.items() for x in xs}) == 14
    masks = {y: mask12(2*x for x in xs) for y, xs in data.items()}
    assert masks == {0: (7, 0, 0, 0), 1: ZERO12, 3: ZERO12, 5: ZERO12}
    active = sum(v != ZERO12 for v in masks.values())
    assert Fr(active, 2) == Fr(1, 2)
    results["MASS"] = (sum(map(len, data.values())), active, 2, Fr(active, 2))


def finite(results):
    """Finite factorizations and parity test of Tao Zhang, arXiv:2607.15632, Section 3."""
    f = (0, 5, 0, 7, 9, 2, 10, 4, 7, 8, 10, 10)
    e0 = {(x, y) for y, x in enumerate(f)}
    b0 = {(x, 0) for x in range(12)}
    b1 = {(x, -x % 12) for x in range(12)}
    b2 = {((3*c+4*a) % 12, (4*a+6*b) % 12)
          for a, b, c in product(range(3), range(2), range(2))}
    fibers = defaultdict(set)
    for x, y in e0:
        fibers[y % 2, (x-y) % 3].add(x % 4)
    assert len(fibers) == 6 and all(v in ({0, 2}, {1, 3}) for v in fibers.values())
    for b in (b0, b1, b2):
        assert len(b) == 12 and len({
            ((x+s) % 12, (y+t) % 12) for x, y in e0 for s, t in b}) == 144

    def crt(x, y, t):
        return ((25*x + 36*t) % 60, y % 12)

    F = {crt(x, y, t) for t, b in enumerate((b0, b2, b2, b1, b1)) for x, y in b}
    E = {crt(x, y, 0) for x, y in e0}
    assert (len(F), len(E)) == (60, 12)
    assert len({((x+s) % 60, (y+t) % 12) for x, y in E for s, t in F}) == 720
    for x, y, t in product(range(12), range(12), range(5)):
        u, v = crt(x, y, t)
        assert (u % 12, v, u % 5) == (x, y, t)
    assert sorted((x+y) % 12 for x, y in e0) == list(range(12))
    dual = {(5*a % 12, b, 3*a % 5) for a, b in product(range(60), range(12))}
    assert len(dual) == 720
    results["SEED"] = (len((b0, b1, b2)), len(fibers), len(F), len(E), len(dual))

    lower = []
    evaluated = 0
    for u, v in product(range(12), repeat=2):
        masks = [mask12(u*x + v*y for x, y in b) for b in (b0, b1, b2)]
        assert (masks[0] == ZERO12) == (u != 0)
        assert (masks[1] == ZERO12) == (u != v)
        assert (masks[2] == ZERO12) == (
            (u % 4 == 2) or (v % 2 == 1) or ((u+v) % 3 != 0))
        w = tuple(x + 2*y + 2*z for x, y, z in zip(*masks))
        assert (w == ZERO12) == all(a == ZERO12 for a in masks)
        # u = 5 a1 mod 12, 3 a1 = 0 mod 5. Thus a1 = 5 u mod 60.
        a1 = (5*u) % 60
        assert a1 % 5 == 0 and 5*a1 % 12 == u
        assert w == mask12((a1//5)*x + v*y for x, y in F)
        evaluated += 1
        if w != ZERO12:
            norm = norm12(w)
            assert norm[1:] == (0, 0, 0) and norm[0] >= 144
            lower.append(norm[0])
    assert min(lower) == 144
    assert not any(all((a-b) % 4 == 2 for a, b in ((x,y),(x,z),(y,z)))
                   for x, y, z in product(range(4), repeat=3))
    parity = sum(a+b == 3 and a == b for a, b in product(range(4), repeat=2))
    assert parity == 0
    results["GAP"] = (evaluated, min(lower), parity)
    return F, E


def lift(results, F, E):
    N = 1200
    k1, k2 = N//60, N//12
    assert k1 == 20 and k2 == 100
    FN = {(x+60*r, y+12*s) for x, y in F for r, s in product(range(k1), range(k2))}
    assert len(FN) == 120000
    assert all(0 <= x < N and 0 <= y < N for x, y in FN)
    # Every R_N representative hits one residue. D_N=E+N F_N is
    # injective by reduction since the small digits E are distinct modulo N.
    assert len({(x % N, y % N) for x, y in E}) == 12
    seen = bytearray(N*N)
    for x, y in FN:
        for u, v in E:
            j = ((x+u) % N) * N + ((y+v) % N)
            assert seen[j] == 0
            seen[j] = 1
    assert seen.count(1) == N*N == len(FN)*len(E) == 1440000
    assert Fr(1258*1210, 1199**2) < 2 and Fr(70, N) < Fr(1, 2)
    assert len(FN)//(k1*k2) == 60 and 60//5 == 12
    # The strict pi < 22/7 gives the strict endpoint of this rational bound.
    gap = Fr(60*2*22*35, 7*N)
    assert gap == 11 and gap < 12
    for m in (k1, k2):
        assert all((b-c) % m != 0 for b, c in product(range(m), repeat=2) if b != c)
    bins = k1*k2
    first = len(FN) // bins
    results["WINDOW"] = (k1, k2, seen.count(1), len(FN), bins, first, first//5, gap)

    # Positive control. E is a graph over its second coordinate.
    assert all(mask12(v*y for _, y in E) == ZERO12 for v in range(1, 12))
    h = Counter(((x-u) % 60, (y-v) % 12) for x, y in E for u, v in E)
    assert h[0, 0] == 12 and sum(h.values()) == 144
    # Integer numerator of the normalized positive-definite weight.
    counts = Counter()
    for x, y in F:
        for (u, v), mult_ in h.items():
            counts[(x+u) % 60, (y+v) % 12] += mult_
    assert len(counts) == 720 and set(counts.values()) == {12}
    assert all(h[(x-u) % 60, (y-v) % 12] == 0 for x, y in F for u, v in F if (x,y) != (u,v))
    results["WEAK"] = (len(E), h[0, 0], len(counts))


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

    results = {
        "SWITCH3": switch3(),
        "COVER3": cover3(),
        "PLANE3": plane3(),
        "INACTIVE3": inactive3(),
        "REPEAT3": repeat3(),
        "IRR3": irr(3),
        "IRR4": irr(4),
        "RAWLINE3": rawline3(),
        "CONTENT": content(),
        "COLLISION": collision(),
    }
    projector(results)
    lattice(results)
    clock(results, sys.argv[1:] == ["--mutate"])
    graph(results)
    embedding(results)
    rows(results)
    results["MERGE"] = merge()
    results["CRITICAL"] = critical()
    results["MODP"] = mod_p()
    tile, complement = finite(results)
    lift(results, tile, complement)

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
