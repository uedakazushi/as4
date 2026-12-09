"""Exact mixed-block and filtered quantum presentations on the four-point rank-five chart."""
from functools import cache
from itertools import combinations,product

import sympy as sp

A,B,c=sp.symbols('A B c',nonzero=True)
t,u,m=sp.symbols('t u m',nonzero=True)
eps=sp.Matrix([[0,1],[-1,0]])
symmetric=sp.Matrix([[0,1],[1,0]])
J=sp.kronecker_product(eps,eps)
pairs=tuple(product(range(2),range(2,4)))


def mixed_blocks():
    symbols=sp.symbols('H:9')
    H=sp.Matrix(4,4,lambda i,j:symbols[3*(i//2+j//2)+i%2+j%2])
    S=H+c*J
    shift=sp.Matrix(4,4,lambda i,j:S[2*(i//2)+j%2,2*(j//2)+i%2])
    assert shift==H-c*J
    L=sp.Matrix([[0,A],[B,0]])
    K=J*sp.kronecker_product(L,symmetric)
    Kt=J*sp.kronecker_product(L.T,symmetric)
    assert K*Kt==A*B*sp.eye(4)
    assert set(K.diagonal())=={A,-A,B,-B}
    b=t*u
    eta=(t+u)/2;gamma=(t-u)/2
    N=eta*sp.diag(1,-1,-1,1)
    Z=(J*(N+gamma*sp.eye(4))).applyfunc(sp.expand)
    assert Z[0,3]==Z[3,0]==t and Z[1,2]==Z[2,1]==u
    assert ((N-gamma*sp.eye(4))*K.subs({A:1,B:b})*(N+gamma*sp.eye(4))
            -b*K.subs({A:1,B:b})).applyfunc(sp.expand)==sp.zeros(4)
    z,delta=sp.symbols('z delta')
    f=(delta**2-c**2)/(z-c)-c
    ratio=lambda v:(v-delta)/(v+delta)
    assert sp.factor(ratio(f)/ratio(z)+(delta+c)/(delta-c))==0


def native_words():
    b=t*u
    ret={(1,0):b,(2,0):1/t,(3,0):1/u,(2,1):t,(3,1):u,(3,2):1}
    def word(w):
        if len(set(w))==4:
            return sp.factor(sp.prod(ret[x,y] for n,x in enumerate(w) for y in w[n+1:] if x>y))
        return m if w in ((0,1,0,1),(1,0,1,0)) else sp.S.Zero
    def residual(f):
        n=sp.cancel(f).as_numer_denom()[0]
        for term in sp.Poly(n,m).terms():
            (deg,),coef=term
            if not deg:assert not coef
            else:assert not sp.rem(coef,(t*u)**2+1,t)
    for w in product(range(4),repeat=4):
        assert word(w)==word(w[1:]+w[:1])
    for i,j in product(range(4),repeat=2):
        for x in range(4):assert word((x,x,i,j))==0
        for (p,q),scalar in ret.items():
            v=word((p,q,i,j))-scalar*word((q,p,i,j))
            if (p,q)==(1,0):v+=b*m*word((2,3,i,j))
            residual(v)

    # The only possible pure-block obstruction to a six-dimensional image.
    pure=sp.Matrix([[m,0,1],[0,m,b],[1,b,0]])
    assert sp.expand(pure.det()+m*(1+b*b))==0
    # The cubic overlap test is complete for the ten ordered quadratic rules.
    def ways(w):
        for n,(x,y) in enumerate(zip(w,w[1:])):
            if x==y:yield {};continue
            if x<y:continue
            out={w[:n]+(y,x)+w[n+2:]:ret[x,y]}
            if (x,y)==(1,0):out[w[:n]+(2,3)+w[n+2:]]=-b*m
            yield out
    @cache
    def reduce_word(w):
        rewrite=next(ways(w),None)
        if rewrite is None:return {w:1}
        return normal(rewrite)
    def normal(rows):
        out={}
        for key,co in rows.items():
            for w,f in reduce_word(key).items():out[w]=out.get(w,0)+co*f
        return out
    for w in product(range(4),repeat=3):
        choices=list(ways(w))
        if len(choices)!=2:continue
        x,y=map(normal,choices)
        for key in set(x)|set(y):residual(x.get(key,0)-y.get(key,0))


if __name__=='__main__':
    mixed_blocks()
    native_words()
    print('PASS. Möbius identity, mixed orderings, cyclic native words and all cubic overlaps.')
