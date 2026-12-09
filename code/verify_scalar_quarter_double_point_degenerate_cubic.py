"""All rank-deficient ternary cubic corrections at a single base double point."""
from functools import cache
from itertools import combinations,product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

i=sp.I
s,v=sp.symbols("s v")


@cache
def quartic():
    words={}
    free=[]
    for w in product(range(3),repeat=4):
        if w in words:
            continue
        orbit=[w[j:]+w[:j] for j in range(4)]
        f=0
        if len(set(orbit))==4:
            f=sp.Symbol("f"+"".join(map(str,w)))
            free.append(f)
        for j,key in enumerate(orbit):
            words[key]=i**j*f
    return sp.Matrix(9,9,lambda a,b:words[a//3,a%3,b//3,b%3]),free


def system(case,pars):
    if case==1:
        p,u,w=pars
        G={(0,1,2):1,(1,2,0):-i,(1,0,2):p,(1,1,2):u,(1,2,2):w}
        pivot=(5,6,1)
    else:
        A,C=pars
        G={(1,0,2):1,(1,1,0):i,(0,2,2):-i,(0,0,0):A,(0,2,0):C}
        pivot=(8,3,4)
    L=sp.Matrix(3,9,lambda r,n:G.get((r,n//3,n%3),0))
    R=sp.Matrix(3,9,lambda r,n:G.get((n//3,n%3,r),0))
    E=sp.Matrix.vstack(L.row(0),L.row(1),R.row(2 if case==1 else 0))
    rest=sorted(set(range(9))-set(pivot))
    assert not E[:,list(pivot)].det().free_symbols
    P=sp.eye(9)[:,rest]-sp.eye(9)[:,list(pivot)]*E[:,list(pivot)].inv()*E[:,rest]
    assert E*P==sp.zeros(3,6) and sp.Matrix.vstack(L,R).rank()==3
    W,fs=quartic()
    equations=sp.linear_eq_to_matrix(list(P.T*W*P),fs)[0]
    return E,L-i*R,equations


def exceptional_values(matrix):
    mat=DomainMatrix.from_Matrix(matrix,extension=True).to_field()
    rows=mat.transpose().rref()[1]
    cols=mat.extract(rows,range(matrix.cols)).rref()[1]
    det=sp.cancel(mat.domain.to_sympy(mat.extract(rows,cols).det()))
    return set(sp.solve(det,s))


def restrictions(case,pars):
    E,C,eq=system(case,pars)
    kernel=eq.nullspace()
    W,fs=quartic()
    forms=[W.xreplace(dict(zip(fs,k))) for k in kernel]
    if case==1:
        p,u,w=pars
        tangent=sp.kronecker_product(sp.eye(3).row(0),sp.eye(3).row(0))
        assert E*tangent.T==sp.zeros(3,1)
        null=sp.Matrix.hstack(*C.nullspace())
        if all((tangent*F*null).applyfunc(sp.cancel)==sp.zeros(1,null.cols) for F in forms):
            return
        points=[sp.Matrix([[u,-p-1,0]]),sp.Matrix([[w,0,i-p]])]
        for pt in points:
            coeff=pt*C
            if not any(coeff):
                continue
            test=sp.kronecker_product(pt,pt)
            if not any((test*E.T).applyfunc(sp.expand)):
                rem=sp.Matrix.hstack(*coeff.nullspace())
                if all((test*F*rem).applyfunc(sp.cancel)==sp.zeros(1,rem.cols) for F in forms):
                    return
        raise AssertionError(("missing second point",pars))
    A,C0=pars
    point=sp.Matrix([[1,v,-i*v]])
    square=sp.kronecker_product(point,point)
    poly=v**2-C0*v+A/i
    assert all(sp.rem(f,poly,v).expand()==0 for f in square*E.T)
    direction=point*C
    # Its coefficient on the first cubic slice is one, for every v.
    assert sp.Matrix.vstack(direction,E.row(1),E.row(2)).rank()==3
    divisor=sp.Poly(poly,v,extension=True)
    for F in forms:
        row=square*F
        for a,b in combinations(range(9),2):
            rem=sp.rem(row[a]*direction[b]-row[b]*direction[a],poly,v).expand()
            if rem:
                assert s not in sp.sympify(A).free_symbols
                divisor=divisor.gcd(sp.Poly(rem,v,extension=i))
    assert divisor.degree()>0


def main():
    for u,w in product((0,1),repeat=2):
        pars=(s,u,w)
        roots=exceptional_values(system(1,pars)[-1])
        assert roots=={0,1,-1,i,-i}
        restrictions(1,pars)
        for p in roots:
            restrictions(1,(p,u,w))
    assert exceptional_values(system(2,(s,1))[-1])=={i/2}
    for pars in ((s,1),(i/2,1),(1,0),(0,0)):
        restrictions(2,pars)
    print("PASS defective cubic supports at a local double point, both support planes, all univariate determinantal exceptions and second base points")


if __name__=="__main__":
    main()
