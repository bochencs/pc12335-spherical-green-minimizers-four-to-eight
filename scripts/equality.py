"""Check the four certificate identities needed to characterize equality."""
import gzip
import hashlib
import json
from pathlib import Path

raw = (Path(__file__).resolve().parent.parent / 'certificates' / 'certificate7.json.gz').read_bytes()
assert hashlib.sha256(raw).hexdigest() == '166100dfd18e1acb224739643975b0f69f53cfd51f137a3e1f6c192f65bf959e'
data = json.loads(gzip.decompress(raw))
target = {0: [], 1: [], 2: []}
for k, shape, seeds, scale, u, q in data['blocks']:
    if shape == [7]:
        target[k].append((seeds, u))
for k in range(3):
    [(seeds, u)] = target[k]
    assert len(set(tuple(s) for s in seeds)) == len(seeds)
    if k == 0:
        for coefficients, expected in [
                ([3, 0, -6, -7, 0, 3, -3, -2, 0, 2, 3, -7], {(0, 0, 0): -19, (0, 1, 1): 4}),
                ([1, 0, -2, -1, 0, 1, 3, -2, -4, 2, 1, -1], {(0, 0, 0): -5, (1, 2, 7): 8})]:
            assert len(u[0]) == len(coefficients)
            values = [sum(c*x for c, x in zip(coefficients, row)) for row in u]
            assert {tuple(s): v for s, v in zip(seeds, values) if v} == expected
    elif k == 1:
        assert {tuple(s): r[9] for s, r in zip(seeds, u) if r[9]} == {(0, 0, 0): 1}
    else:
        assert {tuple(s): r[21] for s, r in zip(seeds, u) if r[21]} == {
            (0, 0, 0, 0): -1, (0, 1, 0, 2): 1, (1, 1, 0, 0): 1}
print("Four exact equality identities checked.")
assert {tuple(s): r[6] for s, r in zip(*target[1][0]) if r[6]} == {(1, 1, 0): 1}

for n, expected_hash in (
        (5, '6ce8fa14376c3e257b1991f79e39a97bc25f1297cfea1d89f8cdbd05f109889a'),
        (6, 'c933dfa8eae79508826158d1d4c3ad0cfd11759ee4ce2c6f0aa35d164b1d7b2a')):
    raw = (Path(__file__).resolve().parent.parent / 'certificates' / f'certificate{n}.json.gz').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == expected_hash
    data = json.loads(gzip.decompress(raw))
    for order in (1, 2):
        [(seeds, u)] = [(s, t) for k, shape, s, _, t, _ in data['blocks'] if k == order and shape == [n]]
        assert len(seeds) == len(set(tuple(s) for s in seeds))
        if n == 5 and order == 1:
            assert {tuple(s): r[9] for s, r in zip(seeds, u) if r[9]} == {(0, 0, 0): 1}
            assert {tuple(s): r[6] for s, r in zip(seeds, u) if r[6]} == {(1, 1, 0): 1}
        elif n == 5 and order == 2:
            assert {tuple(s): r[0]-r[3] for s, r in zip(seeds, u) if r[0] != r[3]} == {
                (0, 0, 0): -1, (0, 0, 1): -1, (1, 0, 0): 2, (1, 0, 1): 2}
        elif n == 6 and order == 1:
            assert {tuple(s): r[2] for s, r in zip(seeds, u) if r[2]} == {(0, 0): 1}
        else:
            assert {tuple(s): r[6] for s, r in zip(seeds, u) if r[6]} == {(0, 0, 0): 1}
print('Additional tensor identities for N=5,6,7 checked.')
