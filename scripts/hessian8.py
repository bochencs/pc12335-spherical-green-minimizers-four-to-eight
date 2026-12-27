"""An integer-interval proof of positivity transverse to rotations at the antiprism."""
from functools import lru_cache
from itertools import combinations
from math import isqrt

D = 1 << 128


class Interval:
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        if isinstance(other, int):
            return Interval(self.lo + other*D, self.hi + other*D)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            a,b = self.lo*other, self.hi*other
            return Interval(min(a,b), max(a,b))
        products = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(products)//D, -((-max(products))//D))

    __rmul__ = __mul__


def cubic(x):
    return ((35*x-93*D)*x+121*D**2)*x - 31*D**3


lower, upper = 0, D
while lower+1 < upper:
    m = (lower+upper)//2
    if cubic(m) < 0:
        lower = m
    else:
        upper = m
assert cubic(lower)<0<cubic(upper)
t = Interval(lower, upper)
r2 = 1-t
root = isqrt(D*D//2)
assert 2*root**2 < D**2 < 2*(root+1)**2
h = Interval(root, root+1)
cos = [1,h,0,-h,-1,-h,0,h]
vertices = tuple(range(8))
edges = list(combinations(vertices, 2))
g = {(i,j): r2*cos[j-i]+t*(-1)**(j-i) for i,j in edges}


@lru_cache(None)
def weighted(remaining, used):
    # Include the empty matching and every matching on the remaining vertices.
    if len(remaining)<2:
        return (945,315,63,9,1)[used]
    i = remaining[0]
    answer = weighted(remaining[1:],used)
    for s,j in enumerate(remaining[1:],1):
        answer += g[i,j]*weighted(remaining[1:s]+remaining[s+1:],used+1)
    return answer


basis = range(3,16)
H = [[Interval(0,0) for _ in range(16)] for _ in range(16)]
derivative = {}
for i,j in edges:
    rem = tuple(k for k in vertices if k not in (i,j))
    factor = weighted(rem,1)
    c, s, z = cos[j-i], cos[(j-i-2)%8], (-1)**(j-i)
    derivative[i,j] = {2*i:r2*s, 2*i+1:r2*t*(c-z), 2*j:-r2*s, 2*j+1:r2*t*(c-z)}
    for k in (i,j):
        H[2*k][2*k] -= factor*g[i,j]*r2
        H[2*k+1][2*k+1] -= factor*g[i,j]*r2*t
    dots = ((r2*c, r2*t*s), (-r2*t*s, r2*t*(t*c+r2*z)))
    for a in range(2):
        for b in range(2):
            entry = factor*dots[a][b]
            H[2*i+a][2*j+b] += entry
            H[2*j+b][2*i+a] += entry

for first,second in combinations(edges,2):
    if set(first).intersection(second):
        continue
    rem = tuple(k for k in vertices if k not in first and k not in second)
    factor = weighted(rem,2)
    for i,x in derivative[first].items():
        for j,y in derivative[second].items():
            value = factor*x*y
            H[i][j] += value
            H[j][i] += value

error = max(sum(H[i][j].hi-H[i][j].lo for j in basis) for i in basis)
A = [[H[i][j].lo-(error if i==j else 0) for j in basis] for i in basis]
assert A==list(map(list,zip(*A)))
last = 1
print("t numerator endpoints", lower, upper)
print("denominator", D, "maximum row error numerator",error)
for i in range(13):
    pivot = A[i][i]
    assert pivot>0
    print("positive leading minor",i+1,"bit length", pivot.bit_length())
    for j in range(i+1,13):
        for k in range(j,13):
            numerator = pivot*A[j][k]-A[i][j]*A[i][k]
            A[j][k], remainder = divmod(numerator,last)
            assert remainder==0
    last = pivot
