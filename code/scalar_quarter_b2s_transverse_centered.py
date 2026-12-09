"""Centered two-parent incidence and the homogeneous native flattening of the B2s difference chart."""
from functools import cache, reduce
from itertools import combinations
from math import prod

from flint import fmpq_mpoly_ctx

import scalar_quarter_b2s_ordinary_transverse as source


ring = fmpq_mpoly_ctx.get(('U','V','H','D','s','t','e','k','j'))
U,V,H,D,s,t,e,k,j = ring.gens()
zero,one = ring.constant(0),ring.constant(1)
B = V+3*s*s+t*t
A = U-s**3+B*s-3*s*t*t
a,b = s+t+1,s-t-1
h,d = (H+B-(s+t)**2)/2,(D-B+(s-t)**2)/2
coordinates = (A,B,a,h,b,d,e,k,j)
ordinary = (e,k-1,k+1,j-1,j+1,t+1)
six = tuple(range(6))


def monic(f):
    return f/f.leading_coefficient() if f else f


def strip(f,units):
    for g in units:
        while f and not f%g:
            f /= g
    return monic(f)


def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])


def primitive_cofactors(rows):
    cols = len(rows[0])
    v = [(-1)**i*det3(*[[r[c] for c in range(cols) if c!=i] for r in rows]) for i in range(cols)]
    content = reduce(lambda f,g:f.gcd(g),v)
    return [f/content for f in v],content


@cache
def incidence():
    fixed,pivots,rows = source.incidence(False)
    constraints = {i:f.compose(*coordinates) for i,f in rows.items()}
    homogeneous = [[constraints[i].derivative(l) for l in range(4)] for i in (10,13,19)]
    for label,row in zip((10,13,19),homogeneous):
        assert constraints[label]==sum((v*f for v,f in zip((U,V,H,D),row)),zero)
    kernel,content = primitive_cofactors(homogeneous)
    assert strip(content,ordinary)==1
    values = {6:one}
    for pivot,row in reversed(pivots):
        row = [f.compose(*coordinates) for f in row]
        numerator = -sum((row[n]*v for n,v in values.items()),zero)
        common = numerator.gcd(row[pivot])
        values = {n:v*(row[pivot]/common) for n,v in values.items()}
        values[pivot] = numerator/common
    assert strip(values[6],ordinary)==1
    phase = {source.free[n]:values[n] for n in range(6)}
    phase.update({n:f.compose(*coordinates)*values[6] for n,f in fixed.items()})
    phase[2] += phase[1]
    matrix = [[sum((f.compose(A,B)*phase[i] for i,f in enumerate(col)),zero)
               for col in row] for row in source.matrix()]
    return constraints,kernel,matrix


def project(f,kernel):
    """Put the four defects equal to m times the kernel, representing m by U."""
    grouped = {}
    for powers,c in f.to_dict().items():
        left = powers[:4]
        grouped.setdefault(left,{})[(sum(left),0,0,0)+powers[4:]] = c
    return sum((ring.from_dict(row)*prod(v**i for v,i in zip(kernel,left))
                for left,row in grouped.items()),zero)


def pfaffians(matrix):
    @cache
    def pf(indices):
        if not indices:
            return matrix[0][0]*0+1
        return sum(((-1)**(i+1)*matrix[indices[0]][j]*pf(indices[1:i]+indices[i+1:])
                    for i,j in enumerate(indices[1:],1)),matrix[0][0]*0)
    return pf


def row_coefficients(f):
    def coefficient(m_power,s_power):
        return ring.from_dict({(0,0,0,0,0)+m[5:]:c for m,c in f.to_dict().items()
                               if m[0]==m_power and m[4]==s_power})
    row = [coefficient(0,0),coefficient(0,1),coefficient(1,0)]
    assert f==row[0]+s*row[1]+U*row[2]
    return row


def adapted_entries(matrix):
    letters = {'u':[(2,one)],'v':[(0,one),(1,a),(3,h)],
               'w':[(3,one)],'n':[(0,one),(1,b),(2,d)]}
    @cache
    def pair(word):
        return [sum((xc*yc*source.word(x,y)[i].compose(A,B)
                     for x,xc in letters[word[0]] for y,yc in letters[word[1]]),zero)
                for i in range(12)]
    @cache
    def entry(left,right):
        p,q = pair(left),pair(right)
        real,imag = zero,zero
        for i,j in combinations(range(12),2):
            value = matrix[i][j]*(p[i]*q[j]-p[j]*q[i])
            if i>=6:
                real -= value
            elif j<6:
                real += value
            else:
                imag += value
        return real,imag
    words = ('uw','wu','un','nu','wv','vw','uv','wn')
    return {(i,j,c):f for i,j in combinations(range(8),2)
            for c,f in enumerate(entry(words[i],words[j]))}


def complex_pfaffian(entries):
    def multiply(x,y):
        return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    @cache
    def pf(words):
        if not words:
            return one,zero
        real,imag = zero,zero
        for i,word in enumerate(words[1:],1):
            x,y = multiply((entries[words[0],word,0],entries[words[0],word,1]),pf(words[1:i]+words[i+1:]))
            real += (-1)**(i+1)*x
            imag += (-1)**(i+1)*y
        return real,imag
    return pf(tuple(range(8)))


def adapted_pfaffian(matrix,kernel):
    return complex_pfaffian({indices:project(f,kernel) for indices,f in adapted_entries(matrix).items()})
