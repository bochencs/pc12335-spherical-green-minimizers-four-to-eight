"""Exact membership checks for the four equations used in EIGHT.md."""
import gzip
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from sys import argv


def independent_columns(columns):
    basis = {}
    for col in columns:
        v = list(col)
        for j, row in basis.items():
            if v[j]:
                v = [row[j] * x - v[j] * y for x, y in zip(v, row)]
                divisor = gcd(*v)
                if divisor:
                    v = [x // divisor for x in v]
        if any(v):
            first = next(i for i,x in enumerate(v) if x)
            basis[first] = v
    return len(basis)


def check(blocks):
    for k, shape, expected in [
            (1, [8], {(0,0,0,0): (1,0,0)}),
            (0, [8], {(0,0,1,14): (1225,0,0), (0,0,0,0): (-12250,560,-24)}),
            (2, [8], {(0,0,2,0,1): (35,0,0), (0,0,0,0,0): (70,4,0)}),
            (0, [7,1], {(0,0,7,13): (1,0,0)})]:
        [(seeds, u)] = [(s,m) for r,t,s,_,m,_ in blocks if r==k and list(t)==shape]
        labels = [tuple(s) for s in seeds]
        assert len(set(labels))==len(labels)==len(u) and expected.keys()<=set(labels)
        assert all(len(row)==len(u[0]) for row in u)
        cols=[]
        for column in zip(*u):
            w = [(35*a,35*b-93*c,c) for a,b,c in column]
            for _ in range(3):
                cols.append([x for p in w for x in p])
                w=[(37975*c,a-4235*c,b+93*c) for a,b,c in w]
        rhs=[x for s in labels for x in expected.get(s,(0,0,0))]
        r=independent_columns(cols)
        t=independent_columns([*cols,rhs])
        print("order",k,"shape",shape,"rational ranks",r,t)
        assert r==t


if __name__ == '__main__':
    path = Path(argv[1]) if len(argv) > 1 else Path(__file__).resolve().parent.parent / 'certificates' / 'certificate8.json.gz'
    raw = path.read_bytes()
    print("SHA256",sha256(raw).hexdigest())
    check(json.loads(gzip.decompress(raw))['blocks'])
