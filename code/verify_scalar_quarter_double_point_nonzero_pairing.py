"""Eliminate nonzero alternating marked pairings at a one-point scheme of length two."""
from itertools import product

import sympy as sp

from scalar_quarter_onepoint_ex332_full_ratio_chart import equations,g,h

i=sp.I
a,b,c,d=sp.symbols("a b c d")


def reduced_chart(beta,scale):
    raw,raw_forms=equations(i)
    fixed={g("012"):0,g("112"):beta,g("002"):0}
    if beta:
        fixed.update({g("120"):scale,g("102"):0})
    else:
        fixed[g("102")]=scale
    rows={k:f.xreplace(fixed).expand() for k,f in raw.items()}
    forms=[f.xreplace(fixed).expand() for f in raw_forms]
    jet=h("22")
    while True:
        choices=[]
        for k,f in rows.items():
            for v in f.free_symbols:
                coeff=f.diff(v)
                if coeff and not coeff.free_symbols:
                    choices.append((str(v)[0]!="h",len(f.as_ordered_terms()),str(v),k,v,coeff))
        if not choices:
            break
        *_,key,v,coeff=min(choices)
        sol=sp.expand(-rows[key].subs(v,0)/coeff)
        rows={k:f.subs(v,sol).expand() for k,f in rows.items()}
        forms=[f.subs(v,sol).expand() for f in forms]
        jet=jet.subs(v,sol).expand()
    return [f for f in rows.values() if f],forms,jet


def second_point(forms,subs):
    assert all(sp.cancel(f.subs(subs,simultaneous=True))==0 for f in forms)


def nonzero_vector():
    rows,forms,jet=reduced_chart(1,0)
    assert jet==0
    rows,forms,jet=reduced_chart(1,1)
    assert jet==-i/2
    z=g("110")
    assert sp.Poly(sp.gcd_list(rows),z,extension=i).monic().as_expr()==sp.expand((z-i/2)*(z-3*i/8))
    for v,aa,cc,dd in [(i/2,sp.Rational(1,4),(1-i)/2,(1+i)/4),
                         (3*i/8,sp.Rational(27,32),3*(1-i)/4,9*(1+i)/16)]:
        second_point(forms,{z:v,a:aa,b:1,c:cc,d:dd})

    rows,forms,jet=reduced_chart(0,0)
    second_point(forms,{a:0,b:0,c:1,d:0})

    rows,forms,jet=reduced_chart(0,1)
    v=g("120")
    x,y,z=g("000"),g("010"),g("020")
    assert sp.expand(jet+i*(v+i)/2)==0
    assert any(sp.cancel(f/(g("101")*(v+i))) in (i,-i/2) for f in rows)
    f=next(f for f in rows if f.has(x))
    assert sp.expand(f.subs(g("101"),0)-(v-i)*(x+i*y*z-z**2/2))==0
    # Nonzero horizontal b determines d and a.  At v=i every equation is a
    # multiple of the same monic quadratic in c, including all phase values.
    fixed={b:1,d:-(1-i)*c/2,g("101"):0}
    ff=[f.subs(fixed,simultaneous=True).expand() for f in forms]
    assert ff[4].diff(a)==-1
    aa=ff[4].subs(a,0)
    ff=[f.subs(a,aa).expand() for f in ff]
    second_point(ff,{x:z**2/2-i*y*z,c:z-2*i*y})
    qq=c**2+2*i*c*y-(1+i)*c*z+2*i*x
    assert all(sp.rem(f.subs(v,i),qq,c).expand()==0 for f in ff)


def zero_vector():
    q0,q1,q2,q3,k,l,m,n,z,gamma=sp.symbols("q0 q1 q2 q3 k l m n z gamma")
    Q=sp.Matrix([[q0,q1],[q2,q3]])
    P=sp.Matrix([[0,1],[-1,gamma]])
    s=sp.Matrix([[l,m],[m,n]])
    v=sp.Matrix([[1,k],[k,z]])
    j=sp.Matrix([[0,1],[-1,0]])
    K=sp.kronecker_product(j,v)+sp.kronecker_product(s,j)
    K2=-i*(sp.kronecker_product(j,v)-sp.kronecker_product(s,j))
    M=i*sp.kronecker_product(Q.T,P)
    big=K.row_join(M).col_join((-M.T).row_join(K2))
    first=[0,2,4,6]
    last=[1,3,5,7]
    pivot=big.extract(first,first)
    assert pivot.det()==-1
    cross=big.extract(first,last)
    rem=(big.extract(last,last)+cross.T*pivot.inv()*cross).applyfunc(sp.expand)
    assert sp.expand((rem[0,3]-rem[1,2])/i-gamma*(q2-q1))==0
    real=rem.subs(q2,q1)/i
    assert sp.expand(q3*real[0,2]+q0*real[1,3]-2*q1*real[0,3]-2*gamma*(q0*q3-q1**2))==0


if __name__=="__main__":
    nonzero_vector()
    zero_vector()
    print("PASS all rank-two marked pairings at a finite local double point, four native phase charts and the rank-one square obstruction")
