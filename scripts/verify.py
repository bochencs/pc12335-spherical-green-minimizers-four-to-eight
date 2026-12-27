"""Exact verification of the small-order spherical Green inequality.

Run with Python 3.10 or newer. No third-party packages or numerical SDP
software are used. All computations are over integers.
"""
from collections import Counter
from functools import lru_cache
from gzip import open as gzip_open
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import lcm,comb
import sys
from pathlib import Path


N = int(sys.argv[1])
D = {5:5, 6:4, 7:6, 8:6}[N]
vertices = range(N)
pairs = [None, *combinations(vertices, 2)]
edge = [[0] * N for _ in vertices]
for i, (a, b) in enumerate(pairs[1:], 1):
    edge[a][b] = edge[b][a] = i


def parity(p):
    inversions = sum(u > v for u, v in combinations(p, 2))
    return (-1) ** inversions


# A substitution acts separately on scalar Gram factors and vector indices.
group = [(p, (0,) + tuple(edge[p[a]][p[b]] for a, b in pairs[1:]))
         for p in permutations(vertices)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sorted_product_orbits():
    # Each key is a multiset of nonconstant factors in a Gram monomial.
    labels = {}
    for degree in range(D+1):
        for mon in combinations_with_replacement(range(1, len(pairs)), degree):
            if mon in labels:
                continue
            for _, f in group:
                labels[tuple(sorted(f[i] for i in mon))] = mon
    require(len(labels) == comb(len(pairs)-1+D,D), "incomplete Gram monomial list")
    require(len(set(labels.values())) == {5:64, 6:34, 7:268, 8:297}[N], "wrong orbit count")
    return labels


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
    # Relative to denominator/10^13, floor the entries then subtract n I.
    # The residual has nonnegative quadratic form by the row sum bound.
    n = len(matrix)
    a = [[v * 10**13 // denominator - (n if i == j else 0)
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
    changes = [[(i, x) for i, x in enumerate(row) if x] for row in transform]
    q = [[sum(x*y*matrix[i][j] for i, x in ri for j, y in rj)
          for rj in changes] for ri in changes]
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
    part = Counter()
    for i, seed in enumerate(seeds):
        weighted = Counter()
        for coeffs, qi in zip(signed, q[i]):
            for root, val in coeffs.items():
                weighted[root] += val*qi
        for root, val in weighted.items():
            if not val:
                continue
            others = groups[root]
            weight = val * (len(r)//len(others)) * len(orbits[i])
            counts = Counter()
            for b in others:
                for coeff, mon in multiply_kernel(k, seed, b, labels):
                    counts[mon] += coeff
            for mon, count in counts.items():
                part[mon] += weight*count
    for mon, val in part.items():
        total[mon] += val * (common//scale)
    return n


def verify(certificate):
    def integers_only(value):
        return type(value) is int or (isinstance(value, list) and all(integers_only(v) for v in value))
    require(all(integers_only(v) for v in certificate.values()), "noninteger data")
    labels = sorted_product_orbits()
    denominator = certificate["denominator"]
    blocks = certificate["blocks"]
    require(denominator > 0 and all(b[3] > 0 for b in blocks), "negative multiplier")
    common = lcm(*(b[3] for b in blocks))
    total = Counter()
    sizes = [add_block(total, labels, block, denominator, common) for block in blocks]
    print(len(sizes), "positive matrices, orders", sizes, flush=True)
    # All 4-by-4 minors of a N-by-N Gram matrix in R^3 are zero.
    for overlap, extra, coeff in certificate["minors"]:
        require(8-N <= overlap <= 4 and len(extra) == D-4 and all(i in range(len(pairs)) for i in extra),
                "invalid minor")
        for p in permutations(range(4-overlap, 8-overlap)):
            edges = extra + [edge[i][j] for i, j in enumerate(p)]
            key = labels[tuple(sorted(filter(None, edges)))]
            total[key] += common * coeff * parity(p)
    target = {5:(11,50,15), 6:(17,105,63,3), 7:(6,49,49,7)}[N]
    for k, coef in enumerate(target):
        key = labels[tuple(edge[2*j][2*j+1] for j in range(k))]
        total[key] -= common*denominator*coef
    require(all(x == 0 for x in total.values()), "nonzero coefficient residual")
    print("All",len(set(labels.values())),"orbit coefficients agree exactly.")


if __name__ == "__main__":
    repo_root = Path(__file__).resolve().parent.parent
    data = repo_root / "certificates" / f"certificate{N}.json.gz"
    with gzip_open(data, "rt") as f:
        cert = json.load(f)
    verify(cert)
