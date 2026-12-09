"""Native mixed graph pencils, central quadratic products, and Weyl presentation on the pure two-plane chart."""
from itertools import product

import sympy as sp


def pencils():
    a,b,h,k,g,t=sp.symbols('a b h k g t')
    F=sp.Matrix([[h,a],[a,k]]);G=sp.Matrix([[h,b],[b,k]])
    eps=sp.Matrix([[0,1],[-1,0]]);I=sp.eye(2)
    pure=2*h*k-a*a-b*b
    for sign,K,H in [(1,F,G),(-1,G,F)]:
        out=(sign*t*t*eps*K-2*g*t*I-sign*eps*H).det()
        goal=K.det()*(t**4-1)+(4*g*g-(a-b)**2)*t*t
        assert sp.factor(out-goal+(t*t-1)*pure)==0
    mixed_odd=2*g*sp.kronecker_product(eps,eps)+sp.Matrix.vstack(sp.Matrix.hstack(sp.zeros(2),F-G),sp.Matrix.hstack(G-F,sp.zeros(2)))
    assert sp.expand(mixed_odd.det()-((a-b)**2-4*g*g)**2)==0
    # Pure sector in order (c,xy-yx,zw), with tr(c^2)=2.
    M=sp.Matrix([[2,0,a+b],[0,2,a-b],[a+b,a-b,2*h*k]])
    assert sp.factor(M.det()-4*pure)==0


def example():
    I=sp.I;F=sp.Matrix([[1,1],[1,sp.Rational(5,2)]]);G=sp.Matrix([[1,2],[2,sp.Rational(5,2)]])
    O=sp.Matrix([[1,0],[-sp.Rational(8,5),-1]])
    D=O*sp.Matrix([[1,1-2*I],[0,I]])
    assert (D.T*G*D-F).applyfunc(sp.expand)==sp.zeros(2)
    Z=-G*D
    assert sp.simplify((Z[0,1]-Z[1,0])**2-1)!=0
    P=sp.zeros(2);M=sp.Matrix.vstack(sp.Matrix.hstack(P,Z,P,G),sp.Matrix.hstack(Z.T,P,F,P),
                                     sp.Matrix.hstack(P,F,P,Z.T),sp.Matrix.hstack(G,P,Z,P))
    assert M.rank()==4
    assert (D.inv()+F.inv()*Z.T).applyfunc(sp.simplify)==sp.zeros(2)


def native_words():
    a,b,h,k=sp.symbols('a b h k');Z=sp.Matrix(2,2,sp.symbols('z:4'))
    F=sp.Matrix([[h,a],[a,k]]);G=sp.Matrix([[h,b],[b,k]])
    S=sp.zeros(2).row_join(Z).col_join(Z.T.row_join(sp.zeros(2)))
    def value(w):
        count=sum(i<2 for i in w)
        if count==4:return int(w in ((0,1,0,1),(1,0,1,0)))
        if count==0:return [2*k*k,k*(a+b),2*h*k,h*(a+b),2*h*h][w.count(2)]
        if count!=2:return 0
        rotations=[w[i:]+w[:i] for i in range(4)]
        for u,v,p,q in rotations:
            if u<2 and v<2 and p>=2 and q>=2:
                return (F if u==0 else G)[p-2,q-2] if u!=v else 0
        u,p,v,q=next(w for w in rotations if w[0]<2)
        return S[2*u+p-2,2*v+q-2]
    def vanish(f):
        assert sp.rem(sp.expand(f),2*h*k-a*a-b*b,k)==0
    for w in product(range(4),repeat=4):assert value(w)==value(w[1:]+w[:1])
    for w in product(range(4),repeat=2):
        xy=value((0,1)+w);yx=value((1,0)+w)
        assert value((0,0)+w)==value((1,1)+w)==0
        assert sp.expand(value((2,2)+w)-h*(xy+yx))==0
        assert sp.expand(value((3,3)+w)-k*(xy+yx))==0
        assert value((2,3)+w)==value((3,2)+w)
        vanish(value((2,3)+w)-a*xy-b*yx)


if __name__=='__main__':
    pencils()
    native_words()
    example()
    print('PASS. Native pure sector, graph spectral separation, all 256 cyclic words and nonempty Weyl family.')
