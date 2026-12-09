"""Recover the three normalized s=r² minors in Z[k][n,r,ell] from n-slices."""
import math
from functools import lru_cache
from itertools import combinations

from flint import fmpq
from verify_first_I_qplus_gdim269_diagonal_empty import (
    CTX, N, R, L, ZERO, ONE, SETS, max_assignment, primitive,
)

SOURCE_SCALES = ((34,33,30,8),(34,32,30,8),(31,31,28,8))
COLUMN_SCALES = ((2,0,2,0),(3,2,3,1),(3,0,1,0),(4,2,2,1),(4,0,0,0),
                 (2,1,2,1),(3,3,3,2),(3,1,1,1),(3,2,2,2))


def scale(exponents):
    return math.prod(f**t for f,t in zip((R,R-1,R+1,R**2+1),exponents,strict=True))


@lru_cache(None)
def boundary_factor(a,b):
    return (R-1)**a*(R+1)**b


def determinant(rows):
    # Store each exterior minor with its individual r=±1 factors removed.
    minors = {0:(ONE,ZERO,(0,0))}
    for degree,row in enumerate(rows,1):
        nxt = {}
        for columns in combinations(range(9),degree):
            mask = sum(1<<j for j in columns)
            parents = [minors[mask^(1<<j)] for j in columns]
            orders = [min(item[2][i] for item in parents) for i in range(2)]
            a,b = ZERO,ZERO
            for j,(v,w,exponents) in zip(columns,parents,strict=True):
                c,d = row[j]
                factor = boundary_factor(exponents[0]-orders[0],exponents[1]-orders[1])
                wd = w*d
                u,z = v*c+wd,v*d+w*c-2*wd
                if (mask>>(j+1)).bit_count()%2:
                    a,b = a-u*factor,b-z*factor
                else:
                    a,b = a+u*factor,b+z*factor
            assert max(a.total_degree(),b.total_degree()) <= 100
            if a or b:
                for i,f in enumerate((R-1,R+1)):
                    while not a%f and not b%f:
                        a,b = a//f,b//f
                        orders[i] += 1
            nxt[mask] = a,b,tuple(orders)
        assert sum(len(a)+len(b) for a,b,_ in nxt.values()) < 100000
        minors = nxt
    a,b,(u,v) = minors[511]
    return a*boundary_factor(u,v),b*boundary_factor(u,v)


def exact_forms(rows, phase):
    den = math.lcm(*(int(fmpq(v).denominator) for row in rows for g in row for _,v in g['real']))
    def entry(g,j):
        assert not g['imag'] and g['den'] == [[[0,0,0,0,0],'1']]
        data = [{},{}]
        for (i,s,r,e,k),v in g['real']:
            q = fmpq(v)*den
            assert k < 2 and q.denominator == 1
            key = i,2*s+r,e
            data[k][key] = data[k].get(key,0)+q.numerator
        pair = []
        for d in data:
            q,rem = divmod(CTX.from_dict(d),scale(COLUMN_SCALES[j]))
            assert not rem
            pair.append(q)
        return pair
    matrix = [[entry(g,j) for j,g in enumerate(row)] for row in rows]
    common = math.prod(scale(v) for v in COLUMN_SCALES)
    bounds = [max_assignment([[max(ix[0] for ix,_ in g['real']) for g in rows[i]] for i in I]) for I in SETS]
    assert bounds == [16,16,19]
    samples = [[],[],[]]
    for x in range(max(bounds)+1):
        if x % 5 == 0:
            phase(f'native integer n-slices {x} to {min(x+4,max(bounds))}')
        sliced = [[tuple(c.subs({'n':x}) for c in pair) for pair in row] for row in matrix]
        jx = L**2+(R+1)*(x-3)*L+R*x*x-(R**2+4*R+1)*x+3*(R**2+R+1)
        for i,subset in enumerate(SETS):
            if x > bounds[i]:
                continue
            factor,rem = divmod(scale(SOURCE_SCALES[i]),common)
            assert not rem
            factor *= L**2*jx**2
            value = []
            for component in determinant([sliced[j] for j in subset]):
                q,rem = divmod(component,factor)
                assert not rem and q*factor == component
                value.append(q)
            samples[i].append(value)
    forms = []
    for values,bound in zip(samples,bounds,strict=True):
        pair = []
        for j in (0,1):
            differences = [v[j] for v in values[:bound-3]]
            result,falling = ZERO,ONE
            for t in range(bound-3):
                term,rem = divmod(differences[0],math.factorial(t))
                assert not rem
                result += falling*term
                falling *= N-t
                differences = [b-a for a,b in zip(differences,differences[1:])]
            assert all(result.subs({'n':x}) == v[j] for x,v in enumerate(values))
            pair.append(result)
        forms.append(primitive(*pair))
    assert [pair[0].degrees() for pair in forms] == [(8,21,8),(8,22,8),(11,30,11)]
    return forms
