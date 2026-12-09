"""The two nil contractions and their kernel directions on the U111 main projection."""
from itertools import combinations
from functools import lru_cache

import sympy as s
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from verify_cy_three_commutators_reduction import Y


R = fmpq_mpoly_ctx.get(('x','y'))
x,y = R.gens()
zero,one = R.constant(0),R.constant(1)
PAIRS = tuple(combinations(range(4),2))


@lru_cache(None)
def matrix():
    a,c,z,w = Y
    X,H = s.symbols('x y',real=True)
    forms = (a*c,a*z-c**2,a*w-c**2,c*z-a**2,c*w-a**2,z*w+X*a*a+H*c*c)
    data = reconstruct_unit_kernel(forms,(X,H),())
    assert data['uniform_constraint_rank']==54
    result = [[[zero]*12 for _ in range(12)] for _ in range(12)]
    for (i,j),row in zip(combinations(range(12),2),data['kernel'].tolist()):
        transformed = [fmpq_mpoly(str(s.expand(g)).replace('**','^'),R) for g in row]
        result[i][j],result[j][i] = transformed,[-q for q in transformed]
    return result


def word(i,j):
    def sym(a,b):
        return (int((i,j)==(a,b))+int((i,j)==(b,a)))*one/2
    return [sym(0,1),sym(0,2)-sym(1,1),sym(0,3)-sym(1,1),
            sym(1,2)-sym(0,0),sym(1,3)-sym(0,0),
            sym(2,3)+x*sym(0,0)+y*sym(1,1)]+[
            (int((i,j)==(a,b))-int((i,j)==(b,a)))*one for a,b in PAIRS]


def verify():
    a,c,z,w = Y
    net = (a*c,a*w-c*c,c*w-a*a)
    cubics = [s.Poly(letter*q,a,c,w) for q in net for letter in (a,c,w)]
    monomials = sorted(set().union(*(q.monoms() for q in cubics)))
    assert s.Matrix([[q.coeff_monomial(m) for q in cubics] for m in monomials]).rank()==9
    C = matrix()
    def contraction(v):
        return [[sum((q*b for q,b in zip(col,v)),zero) for col in zip(*row)] for row in C]
    for sign in (-1,1):
        rows = [r for j in (0,1,3) for r in contraction([q*(1 if h<6 else sign)
                 for h,q in enumerate(word(2,j))])]
        pivots = []
        left = dict(enumerate(rows))
        for _ in range(12):
            valid = [(i,k) for i,row in left.items() for k,q in enumerate(row) if q and q.is_constant()]
            if not valid:
                break
            i,k = min(valid)
            pivot = left.pop(i)
            pivot = [q/pivot[k] for q in pivot]
            pivots.append((k,pivot))
            for lab,row in left.items():
                if row[k]:
                    left[lab] = [f-row[k]*b for f,b in zip(row,pivot)]
        assert not any(any(row) for row in left.values())
        if sign==1:
            assert len(pivots)==12
            continue
        assert len(pivots)==11
        values = {j:one for j in range(12) if j not in [k for k,_ in pivots]}
        for j,row in reversed(pivots):
            values[j] = -sum((row[k]*v for k,v in values.items()),zero)
        coeff = lambda i,j:sum((q*values[k] for k,q in enumerate(C[i][j])),zero)
        @lru_cache(None)
        def pf(indices):
            if not indices:
                return one
            return sum(((-1)**(k+1)*coeff(indices[0],j)*pf(indices[1:k]+indices[k+1:])
                        for k,j in enumerate(indices[1:],1)),zero)
        assert not pf(tuple(range(6)))
    D = fmpq_mpoly_ctx.get(('x','y')+tuple('v'+str(i) for i in range(12)))
    X,H,*v = D.gens()
    Z = D.constant(0)
    A = [[sum((u*q.compose(X,H) for u,q in zip(v,r)),Z) for r in row] for row in C]
    assert [A[i][5] for i in range(6)]==[4*(X*(v[5]-v[8])+H*(v[10]-v[11])),
                                               4*v[5],-4*v[8],4*v[10],-4*v[11],Z]
    kernels = []
    for mark,other in ((2,3),(3,2)):
        vec = [word(mark,t) for t in (0,1,other)]
        B = []
        for p,q in combinations(vec,2):
            B.append(sum(((p[i]*q[j]-p[j]*q[i]).compose(X,H)*A[i][j]*
                         (int(j<6)-int(i>=6)) for i,j in combinations(range(12),2)),Z))
        kernels.append([B[2],-B[1],B[0]])
    assert kernels==[[2*v[10],-2*v[5],X*(v[5]+v[8])-H*(v[10]+v[11])-v[3]-2*v[7]],
                     [-2*v[11],2*v[8],-2*v[7]]]
    print('PASS: both marked U111 main nil contractions have rank two, with nonzero direction on the a,c plane.')


if __name__=='__main__':
    verify()
