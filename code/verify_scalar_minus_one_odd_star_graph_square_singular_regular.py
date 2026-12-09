"""All-parameter Koszul ranks over Q[lambda,lambda^{-1}] using only unit pivots."""
from collections import Counter
from functools import lru_cache
from itertools import product

import sympy as sp
from flint import fmpq,fmpq_poly

from verify_scalar_minus_one_odd_star_graph_square_singular_core import (
    C,lam,basis,relations,rules,x,y,z,m,n,o,native,reducer,
)


@lru_cache(None)
def algebra_basis(degree):
    return [(j,w) for j in range(degree//2+1) for w in basis(degree-2*j)]


def third_differential():
    _,matrix=native(x*x.T,y*y.T+z*z.T,y.row_join(sp.zeros(3,1)),
                    sp.diag(-1,1,1),1,lam,full_tensor=True)
    matrix=matrix.subs({m:0,n:0,o:1})
    words=[''.join(pair) for pair in product('xyzt',repeat=2)]
    top={u+v:matrix[i,j] for i,u in enumerate(words) for j,v in enumerate(words) if matrix[i,j]!=0}
    assert top['zzzz']==1 and top=={w[-1]+w[:-1]:c for w,c in top.items()}
    columns=[{j:fmpq_poly([int(e) for e in reversed(sp.Poly(matrix[i,j],lam).all_coeffs())])
              for j in range(16) if matrix[i,j]!=0} for i in range(16)]
    assert unit_rank(columns)==6
    rels=relations(lam)
    relation_matrix=sp.Matrix([[r.get(w,0) for r in rels] for w in words])
    pivots=[words.index(w) for w in ('xy','ty','zt','yz','zx','yy')]
    minor=relation_matrix[pivots,:]
    assert minor.det() in (1,-1)
    inverse=minor.inv()
    result=[]
    for last in 'xyzt':
        column=[]
        for letter in 'xyzt':
            slice_=sp.Matrix([top.get(w+letter+last,0) for w in words])
            coeffs=inverse*slice_[pivots,:]
            assert (relation_matrix*coeffs-slice_).applyfunc(sp.expand).is_zero_matrix
            column.extend((i,letter,c) for i,c in enumerate(coeffs) if c)
        result.append(column)
    return result


# Each word has a fixed degree. The missing length recovers the power of the
# central C, so its coefficient may be evaluated at C=1 during this reduction.
_normal=reducer({w:{u:sp.sympify(c).subs(C,1) for u,c in r.items()} for w,r in rules.items()})


@lru_cache(None)
def normal_word(w):
    return _normal({w:1})


@lru_cache(None)
def as_laurent(value):
    numerator,denominator=sp.fraction(sp.cancel(value))
    den=sp.Poly(denominator,lam)
    assert len(den.terms())==1
    coeffs=sp.Poly(numerator/den.LC(),lam).all_coeffs()
    return fmpq_poly([fmpq(int(c.p),int(c.q)) for c in reversed(coeffs)]),-den.degree()


def matrix_rows(degree,expansions):
    target=algebra_basis(degree-2)
    positions={term:i for i,term in enumerate(target)}
    rows=[]
    for column in expansions:
        for j,w in algebra_basis(degree-3):
            row={}
            for index,letter,c in column:
                for u,b in normal_word(letter+w).items():
                    shift=(1+len(w)-len(u))//2
                    pos=index*len(target)+positions[j+shift,u]
                    row[pos]=row.get(pos,0)+c*b
            entries={k:as_laurent(v) for k,v in row.items() if sp.expand(v)}
            minimum=min((shift for _,shift in entries.values()),default=0)
            rows.append({k:p.left_shift(shift-minimum) for k,(p,shift) in entries.items()})
    return rows


def valuation(poly):
    return next(i for i in range(len(poly)) if poly[i])


def unit_rank(rows):
    """Return the exact rank only if the entire matrix reduces using Laurent units."""
    rank=0
    while True:
        rows=[row for row in rows if row]
        if not rows:
            return rank
        counts=Counter(k for row in rows for k in row)
        best=None
        for i,row in enumerate(rows):
            for k,value in row.items():
                if value.degree()==0 or value.degree()==valuation(value):
                    cost=(len(row)-1)*(counts[k]-1)
                    if best is None or cost<best[0]:
                        best=(cost,i,k)
                    if cost==0:
                        break
            if best is not None and best[0]==0:
                break
        assert best is not None, 'nonzero residual has no Laurent-unit pivot'
        _,i,k=best
        pivot=rows.pop(i)
        unit=pivot.pop(k)
        degree=unit.degree()
        for row in rows:
            factor=row.pop(k,None)
            if not factor or not pivot:
                continue
            factor=factor/unit[degree]
            if degree:
                common=min(valuation(factor),degree)
                factor=factor.right_shift(common)
                if degree>common:
                    row.update({j:p.left_shift(degree-common) for j,p in row.items()})
            for j,value in pivot.items():
                diff=row.get(j,0)-factor*value
                if diff:
                    row[j]=diff
                else:
                    row.pop(j,None)
            if degree and row:
                power=min(valuation(p) for p in row.values())
                if power:
                    row.update({j:p.right_shift(power) for j,p in row.items()})
        rank+=1


if __name__=='__main__':
    columns=third_differential()
    ranks=[]
    for degree in range(3,11):
        rank=unit_rank(matrix_rows(degree,columns))
        assert rank==4*len(algebra_basis(degree-3))-len(algebra_basis(degree-4))
        ranks.append(rank)
    assert ranks==[4,15,36,70,120,189,280,396]
    print('PASS all nonzero parameters: native top, middle pairing and Laurent-unit Koszul ranks',ranks)
