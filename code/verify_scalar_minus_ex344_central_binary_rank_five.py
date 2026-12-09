"""Native central-square lifts on the mixed-rank-five binary plane, and the one-sided Hilbert bounds."""
from itertools import product

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_ex343_rank_five_four_point_boundary import dense, mixed


def exact_hilbert(rows, parameters, degree):
    field = GaussianMultivariateFunctionField(*parameters)
    relations = [[(a,b,field.from_sympy(co)) for (a,b),co in row.items() if co] for row in rows]
    return hilbert(relations,field,degree)[0]


def one_sided():
    a, b, alpha, beta, t = sp.symbols('a b alpha beta t')
    pure = [{(2,3):1,(3,2):1},{(0,1):1,(2,2):alpha,(3,3):beta}]
    rows = [{(2,0):1},{(1,2):1},
            {(3,0):1,(0,2):a,(0,3):b},{(1,3):1,(2,1):a,(3,1):b}]
    assert exact_hilbert(rows+pure, [a,b,alpha,beta], 3) == [1,4,10,21]
    M, _, _, _ = mixed(dense(t),sp.I/2)
    pairs = list(product(range(2),range(2,4)))
    words = pairs+[w[::-1] for w in pairs]
    rows = [{w:v for w,v in zip(words,M[k,:]) if v} for k in [0,2,3,4]]
    pure[1][2,2] = 1
    assert exact_hilbert(rows+pure,[t,beta],5) == [1,4,10,20,35,57]


def lifted_words():
    b, alpha, beta = sp.symbols('b alpha beta');g = 1+b
    eps = sp.Matrix([[0,1],[-1,0]]);J=sp.kronecker_product(eps,eps)
    s = sp.symbols('s:9');gamma=sp.Symbol('gamma')
    S = sp.Matrix(4,4,lambda i,j:s[3*(i//2+j//2)+i%2+j%2])+gamma*J
    def value(w):
        k=sum(i<2 for i in w)
        if k==0:
            nz=w.count(2)
            return alpha*g if nz==3 else beta*g if nz==1 else 0
        if k!=2:return 0
        rot=[w[i:]+w[:i] for i in range(4)]
        for x,y,p,q in rot:
            if x<2 and y<2 and p>=2 and q>=2:
                return (1 if (x,y)==(0,1) else b) if x!=y and p!=q else 0
        x,p,y,q=next(v for v in rot if v[0]<2)
        return S[2*x+p-2,2*y+q-2]
    for w in product(range(4),repeat=4):assert value(w)==value(w[1:]+w[:1])
    for v in product(range(4),repeat=2):
        assert value((0,0)+v)==value((1,1)+v)==0
        assert value((2,3)+v)==value((3,2)+v)
        assert value((1,0)+v)==b*value((0,1)+v)
        for p,scale in [(2,alpha),(3,beta)]:
            assert sp.expand(value((p,p)+v)-scale*g*value((0,1)+v))==0


if __name__=='__main__':
    lifted_words()
    one_sided()
    print('PASS. Native central-square lifts at all 256 words, exact generic degrees three and five 21,57.')
