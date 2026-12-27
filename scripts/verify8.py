"""Integer verification of the eight-point Green inequality at stationary configurations.

Python 3.10 or later, standard library only. No external data besides the
certificate. All field elements are represented as triples of integers.
"""
from collections import Counter
from functools import lru_cache
from gzip import open as gzip_open
from itertools import combinations, permutations
from math import lcm
import json
from pathlib import Path


N, D = 8, 8
vertices = range(N)
pairs = [None, *combinations(vertices, 2)]
edge = [[0] * N for _ in vertices]
for i, (a, b) in enumerate(pairs[1:], 1):
    edge[a][b] = edge[b][a] = i


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parity(p):
    inversions = sum(u > v for u, v in combinations(p, 2))
    return (-1) ** inversions


group = [(p, (0,) + tuple(edge[p[a]][p[b]] for a, b in pairs[1:]))
         for p in permutations(vertices)]
substitutions = [bytes(f) + bytes(256-len(f)) for _, f in group]


class Monomials(dict):
    """Index the permutation orbits encountered in the expansion."""
    def __missing__(self, mon):
        key = bytes(mon)
        if key not in self:
            orbit = {bytes(sorted(key.translate(s))) for s in substitutions}
            representative = min(orbit)
            self.update(dict.fromkeys(orbit, representative))
        return self.get(key)


def add(x, y):
    return (x[0]+y[0], x[1]+y[1], x[2]+y[2])


def scale_by(x, n):
    return (n*x[0], n*x[1], n*x[2])


def mul(x, y):
    a, b, c = x
    d, e, f = y
    cross = b*f+c*e
    return (a*d+1085*cross-2883*c*f,
            a*e+b*d+93*b*e-121*cross+31*c*f,
            a*f+c*d+35*b*e-121*c*f)


zero = (0, 0, 0)


def dot(row, column):
    out = zero
    for j, x in row:
        out = add(out, mul(x, column[j]))
    return out


def cubic(x, y):
    return 35*x**3 - 93*x*x*y + 121*x*y*y - 31*y**3


width = 1 << 256
low, high = 0, width
while high-low > 1:
    mid = (low+high)//2
    if cubic(mid, width) < 0:
        low = mid
    else:
        high = mid
require(cubic(low, width) < 0 < cubic(high, width), "root isolation failed")


def approximate(triple, denominator):
    # Scale by 10^20. The affine-quadratic polynomial changes by at most
    # (|35b-93c|+70|c|)/width on the enclosing interval in [0,1].
    a, b, c = triple
    require((abs(35*b-93*c)+70*abs(c))*10**20 <= denominator*width,
            "insufficient root precision")
    numerator = a*width**2+(35*b-93*c)*low*width+35*c*low**2
    return (10**20*numerator)//(denominator*width**2)


@lru_cache(maxsize=None)
def subgroups(shape):
    require(all(a > 0 for a in shape) and sum(shape) == N, "bad shape")
    rows = tuple(i for i, count in enumerate(shape) for _ in range(count))
    cols = tuple(j for count in shape for j in range(count))
    r = [(p, f) for p, f in group if all(rows[p[i]] == rows[i] for i in vertices)]
    c = [(p, f, parity(p)) for p, f in group if all(cols[p[i]] == cols[i] for i in vertices)]
    return r, c


def action(p, f, seed):
    edges, marks = seed
    return tuple(sorted(f[i] for i in edges)), tuple(sorted(p[i] for i in marks))


def check_positive(matrix, denominator):
    n = len(matrix)
    a = [[approximate(v,denominator) - (2*n if i == j else 0)
          for j, v in enumerate(row)] for i, row in enumerate(matrix)]
    # Bareiss elimination. The successive diagonal pivots are the leading
    # principal minors of this integer lower bound.
    previous = 1
    for i in range(n):
        pivot = a[i][i]
        require(pivot > 0, "nonpositive minor")
        for j in range(i+1, n):
            for k in range(j, n):
                q, remainder = divmod(pivot*a[j][k]-a[i][k]*a[i][j], previous)
                require(remainder == 0, "nonintegral elimination")
                a[j][k] = q
        previous = pivot


def multiply_kernel(k, left, right, labels):
    a, u = left
    b, v = right
    ab = a + b
    if k == 0:
        yield 1, labels[tuple(sorted(ab))]
    elif k == 1:
        yield 1, labels[tuple(sorted(filter(None, ab+(edge[u[0]][v[0]],))))]
    else:
        # Six times the traceless symmetric product tensor inner product.
        i, j = u
        l, m = v
        for coef, x, y in [(3, edge[i][l], edge[j][m]),
                           (3, edge[i][m], edge[j][l]),
                           (-2, edge[i][j], edge[l][m])]:
            yield coef, labels[tuple(sorted(filter(None, ab+(x, y))))]


def add_block(total, labels, block, denominator, common):
    k, shape, raw, scale, transform, entries = block
    require(k in (0, 1, 2) and scale > 0, "bad tensor or scale")
    d = (D-k)//2
    seeds = []
    for row in raw:
        require(len(row) == d+k and all(i in range(len(pairs)) for i in row[:d])
                and all(i in vertices for i in row[d:]), "bad seed")
        seeds.append((tuple(sorted(filter(None, row[:d]))), tuple(sorted(row[d:]))))
    n = len(transform[0])
    require(n > 0 and len(seeds) == len(transform) and all(len(v) == n for v in transform),
            "incorrect transform shape")
    require(len(entries) == n*(n+1)//2, "incorrect matrix shape")
    matrix = [[0]*n for _ in range(n)]
    seq = iter(entries)
    for i in range(n):
        for j in range(i, n):
            matrix[i][j] = matrix[j][i] = next(seq)
    check_positive(matrix, denominator)
    # Pull the positive matrix back to the coordinate list of seeds.
    changes = [[(i, x) for i,x in enumerate(row) if any(x)] for row in transform]
    q = []
    for row in changes:
        left = [dot(row,column) for column in matrix]
        q.append([dot(other,left) for other in changes])
    r, c = subgroups(tuple(shape))
    orbits = [{action(p, f, b) for p, f in r} for b in seeds]
    # For each right seed sum R C over its distinct row orbit, where C
    # is signed. Cache the R-images with multiplicities.
    orbit_map = {}
    signed = []
    for orbit in orbits:
        column = Counter()
        for b in orbit:
            for p, f, sign in c:
                column[action(p, f, b)] += sign
        coeffs = Counter()
        for b, weight in column.items():
            if not weight:
                continue
            if b not in orbit_map:
                orb = {action(p, f, b) for p, f in r}
                require(len(r) % len(orb) == 0, "bad row orbit")
                root = min(orb)
                for other in orb:
                    orbit_map[other] = root
            coeffs[orbit_map[b]] += weight
        signed.append(coeffs)
    # Each row of q combines right seeds; after row averaging, contract
    # against one left seed and multiply by its row orbit size.
    groups = {}
    for b, root in orbit_map.items():
        groups.setdefault(root, []).append(b)
    part = {}
    for i, seed in enumerate(seeds):
        weighted = {}
        for coeffs, qi in zip(signed, q[i]):
            for root, val in coeffs.items():
                weighted[root] = add(weighted.get(root, zero), scale_by(qi, val))
        for root, val in weighted.items():
            if val == zero:
                continue
            others = groups[root]
            weight = scale_by(val, (len(r)//len(others)) * len(orbits[i]))
            counts = Counter()
            for b in others:
                for coeff, mon in multiply_kernel(k, seed, b, labels):
                    counts[mon] += coeff
            for mon, count in counts.items():
                part[mon] = add(part.get(mon, zero), scale_by(weight, count))
    for mon, val in part.items():
        total[mon] = add(total.get(mon, zero), scale_by(val, common//scale))
    return n


def matchings(labels):
    if len(labels) < 2:
        yield ()
        return
    yield from matchings(labels[1:])
    for i in range(1, len(labels)):
        for rest in matchings(labels[1:i]+labels[i+1:]):
            yield ((labels[0], labels[i]),) + rest


def verify(certificate):
    def integers_only(x):
        return type(x) is int or (isinstance(x, list) and all(integers_only(y) for y in x))
    require(all(integers_only(v) for v in certificate.values()), "noninteger data")
    labels = Monomials()
    denominator = certificate["denominator"]
    blocks = certificate["blocks"]
    require(denominator > 0 and denominator % 1500625 == 0, "bad denominator")
    common = lcm(*(b[3] for b in blocks))
    total = {}
    sizes = [add_block(total, labels, block, denominator, common) for block in blocks]
    print(len(sizes), "positive matrices, orders", sizes, flush=True)
    for overlap, extra, coeff in certificate["minors"]:
        require(0 <= overlap <= 4 and len(extra) == 4 and all(i in range(len(pairs)) for i in extra),
                "invalid minor")
        for p in permutations(range(4-overlap, 8-overlap)):
            codes = extra + [edge[i][j] for i, j in enumerate(p)]
            key = labels[tuple(sorted(filter(None, codes)))]
            total[key] = add(total.get(key, zero), scale_by(coeff, common*parity(p)))
    # A term is 945 times a tangent derivative at w_0 multiplied by a Gram monomial.
    for a, b, extra, coeff in certificate["stationary"]:
        require(a in vertices and b in vertices and len(extra) == 3
                and all(i in range(len(pairs)) for i in extra), "invalid derivative")
        for matching in matchings(tuple(vertices)):
            if not matching or matching[0][0] != 0:
                continue
            j = matching[0][1]
            factor = (0,315,63,9,1)[len(matching)]
            rest = extra + [edge[u][v] for u,v in matching[1:]]
            for i, k, sign in [(a,b,1),(b,a,-1)]:
                codes = rest + [edge[i][j], edge[0][k]]
                key = labels[tuple(sorted(filter(None, codes)))]
                total[key] = add(total.get(key, zero), scale_by(coeff, sign*common*factor))
    constant = (12858825, -286192, -94640)
    target = [constant, *((1500625*v,0,0) for v in [84,126,36,1])]
    for k, coef in enumerate(target):
        key = labels[tuple(edge[2*j][2*j+1] for j in range(k))]
        total[key] = add(total.get(key, zero), scale_by(coef, -common*(denominator//1500625)))
    require(all(x == zero for x in total.values()), "nonzero coefficient residual")
    print(len(certificate["minors"]), "minor terms and", len(certificate["stationary"]),
          "derivative terms.")
    print("All",len(total),"encountered orbit coefficients agree exactly.")


if __name__ == "__main__":
    with gzip_open(Path(__file__).resolve().parent.parent / "certificates" / "certificate8.json.gz", "rt") as f:
        cert = json.load(f)
    verify(cert)
