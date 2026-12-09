#!/usr/bin/env python3
"""Exclude k=j, Aa=1, D_z/D_v=uA in the unrestricted diagonal chart."""
from collections import defaultdict
from functools import reduce
from itertools import combinations
from math import comb
import resource
import signal

from flint import fmpq_mpoly_ctx
from verify_first_I_gdim280_unrestricted_parent import COLUMNS, source_matrix
from verify_first_I_strategy279_joint_nil_phase import Q, projected_forms, reciprocal


R = fmpq_mpoly_ctx.get(('N','X','y','s','r','k'))
N,X,y,s,r,k = R.gens()
one,zero = R.constant(1),R.constant(0)
physical_units = (s,r,k,s-1,s+1,k-1,k+1,k*k+2*k-1)
golden = k*k-k-1


def monic(f):
    return f/f.leading_coefficient() if f else f


def strip(f, units=physical_units):
    if f:
        for unit in units:
            while not f % unit:
                f //= unit
    return monic(f)


def coefficient_blocks(f, indices):
    blocks = {}
    for m,value in f.to_dict().items():
        key = tuple(m[i] for i in indices)
        e = list(m)
        for i in indices:
            e[i] = 0
        blocks.setdefault(key,{})[tuple(e)] = value
    return {t:R.from_dict(b) for t,b in blocks.items()}


def even_powers(bag):
    # The input already combines both affine columns before discarding a unit power of u.
    terms = {e:v for e,v in bag.items() if v}
    lowest = min(e[3] for e in terms)
    assert all((e[3]-lowest)%2==0 for e in terms)
    return R.from_dict({(a,b,c,(h-lowest)//2,i,j):v for (a,b,c,h,i,j),v in terms.items()})


def root_chart(pairs):
    ans = []
    for pair in pairs:
        terms = defaultdict(int)
        for side,f in enumerate(pair):
            for (m,h,A,C,K,a,c,j),v in f.to_dict().items():
                # A=r/u, a=u/r, C=X/u, c=y/u, j=k, delta=r.
                terms[m,C,c,h-A-C+a-c,A-a+side,K+j] += v
        lowest_r = min(t[4] for t,v in terms.items() if v)
        shifted = {(a,b,c,h,i-lowest_r,j):v for (a,b,c,h,i,j),v in terms.items()}
        ans.append(even_powers(shifted))
    return ans


def difference_chart(f):
    # Old N=n, X=uC, y=uc. New y=r(uc)/s-uC is nonzero.
    parts = coefficient_blocks(f,(0,1,2))
    degree = max(sum(t) for t in parts)
    result = sum((p*(r*r+r+1+r*y*N)**a*(r*(y*X-r-1))**b
                  *(s*(y*(X+1)-r-1))**c*r**(degree-a-b-c)
                  for (a,b,c),p in parts.items()),zero)
    assert not result%y
    return strip(result//y)


def minor_conditions():
    n,u,A,C,K,a,c,j = Q.gens()
    E = n*u*A-n*A*A+(u*u-1)*A*C+u*A**3-1
    B = n*u*u*A*a-n*u*A-u*u*A*C+(u*u-1)*A*c+u*u*C*a+u*u-u*A*A*a
    source = projected_forms()
    pair = [(2*u*u*K*E,(K*K-1)*B),
            (u*u*(j*j-1)*reciprocal(B,2),2*j*reciprocal(E,2))]
    mat = []
    for f in root_chart([*pair,source[0],source[2]]):
        blocks = coefficient_blocks(difference_chart(f),(0,1))
        assert set(blocks)<= {(1,0),(0,1),(0,0)}
        mat.append([blocks.get(t,zero) for t in [(1,0),(0,1),(0,0)]])
    # N and X columns are proportional. Their separate 2-minors with
    # the constant column are necessary even at vanishing pivots.
    assert all(mat[i][0]*mat[j][1]==mat[i][1]*mat[j][0] for i,j in combinations(range(4),2))
    def minors(column):
        return [mat[0][column]*q[2]-mat[0][2]*q[column] for q in mat[1:]]
    a = minors(0)
    content = reduce(lambda p,q:p.gcd(q),a)
    assert strip(content)==monic(s-r)
    field = [p//content for p in a]
    def resultant_gcd(idx):
        return strip(field[0].resultant(field[1],idx).gcd(field[0].resultant(field[2],idx)))
    assert resultant_gcd(4)==golden and resultant_gcd(5)==(r-1)**2*(r+1)**2
    assert strip(field[0].compose(N,X,y,s,one,k))==one
    closed = [t.compose(N,X,y,r,r,k) for t in minors(1)]
    # At s=r, r-1 is a unit since s-1 is.
    assert strip(closed[0],physical_units+(r-1,))==golden
    assert strip(closed[1]%golden,physical_units+(r-1,))==(r+1)*(k+2*one/3)


def raw_quadric(row):
    terms = defaultdict(int)
    for (a,b,c,e),f in zip(COLUMNS,row):
        if b:
            continue
        # (x0,x1,x2,beta)=(-1,0,(s+1)y,s+1), A=-1/u, C=X/u.
        for (m,h,A,C,K),v in f.to_dict().items():
            for j in range(c+e+1):
                terms[m,C,c,h-A-C+2*j,0,K] += v*(-1)**(a+A)*comb(c+e,j)
    return strip(even_powers(terms)%golden)


def determinant(matrix):
    if len(matrix)==1:
        return matrix[0][0]
    return sum(((-1)**i*f*determinant([q[:i]+q[i+1:] for q in matrix[1:]])
                for i,f in enumerate(matrix[0])),zero)%golden


def last_specialization():
    native = source_matrix()
    eq = raw_quadric(native[10])
    blocks = coefficient_blocks(eq,(2,))
    assert set(blocks)=={(0,),(1,)}
    offset,slope = blocks[0,],blocks[1,]
    assert strip(slope)==one
    matrix = []
    keys = [(1,0),(0,1),(2,0),(1,1),(0,2)]
    for row in native[:6]:
        parts = coefficient_blocks(raw_quadric(row),(2,))
        p = strip((parts[0,]*slope-parts[1,]*offset)%golden)
        p = p.compose(N-1,X,y,s,r,k)
        blocks = coefficient_blocks(p,(0,1))
        assert set(blocks)<=set(keys)
        matrix.append([blocks.get(t,zero) for t in keys])
    norms = []
    for indices in [(0,1,2,3,4),(0,1,2,3,5)]:
        root = determinant([matrix[i] for i in indices])
        conjugate = root.compose(N,X,y,s,r,1-k)
        norms.append((root*conjugate)%golden)
    assert monic(norms[0].gcd(norms[1]))==(s-1)**26


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    minor_conditions()
    last_specialization()
    print('PASS. Equal ratios, reciprocal first parent coordinates and delta=uA are empty.')


if __name__=='__main__':
    main()
