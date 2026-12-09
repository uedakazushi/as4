#!/usr/bin/env python3
"""Exclude rank-zero contraction at either nil for every first-form coefficient."""
from itertools import product
import resource
import signal

from flint import fmpq_mat
import sympy as sy


THREE=tuple(product(range(3),repeat=3))
FOUR=tuple(product(range(3),repeat=4))
X=3
I=sy.I
lam,alpha,beta,gamma=sy.symbols("lam alpha beta gamma")


def orbit(word):
    result=[word]
    shift=word[1:]+word[:1]
    while shift!=word:
        result.append(shift)
        shift=shift[1:]+shift[:1]
    return result


def symmetric_net():
    p,q,h=sy.symbols("p q h")
    net=(p*q,q*h+p*p,q*q-p*h)
    polys=[sy.Poly(letter*f,p,q,h) for f in net for letter in (p,q,h)]
    monomials=sorted(set().union(*(f.monoms() for f in polys)))
    assert sy.Matrix([[f.coeff_monomial(m) for m in monomials] for f in polys]).rank()==9

    z,rho,x,y,t,symX=sy.symbols("z rho x y t X",nonzero=True)
    # b=X/rho, c=rho^2*h+z*b, a=p, d=rho*q, z=rho^3, t=-z-1/z.
    b=symX/rho
    c=rho**2*h+rho**3*b
    t=-rho**3-rho**(-3)
    T=2*rho**3+t
    last=b*b+c*c+x*p*p+y*p*c+t*b*c
    target=h*symX+rho**3*h*h/T+x*p*p/(rho*T)+rho*y*p*h/T
    assert sy.cancel((last-y*rho*rho*p*symX)/(rho*T)-target)==0
    assert sy.expand(rho*q*b-p*p-(q*symX-p*p))==0
    assert sy.expand((rho*q*c-rho**3*(rho*q*b-p*p))/rho**3-(q*h+p*p))==0
    assert sy.expand(((rho*q)**2-p*c+rho**3*p*b)/rho**2-(q*q-p*h))==0


def cubic():
    reps=sorted({min(orbit(v)) for v in THREE})
    free=sy.symbols("f:"+str(len(reps)))
    f={word:s for u,s in zip(reps,free) for word in orbit(u)}
    conditions=[]
    for i in range(3):
        conditions.extend((f[i,2,2],f[i,0,0]-f[i,1,2]-f[i,2,1],
                           f[i,1,1]+f[i,0,2]+f[i,2,0]))
    m,_=sy.linear_eq_to_matrix(conditions,free)
    assert len(m.nullspace())==2
    base={v:sy.S.Zero for v in THREE}
    base[0,0,0]=sy.S.One
    base[1,1,1]=-sy.S.One
    for u,coeff in [((0,1,2),lam),((0,2,1),1-lam)]:
        for v in orbit(u):
            base[v]=coeff
    assert all(sy.expand(h.subs({s:base[u] for u,s in zip(reps,free)}))==0
               for h in conditions)
    assert all(base[u]==base[orbit(u)[-1]] for u in THREE)
    return base


def quartic(f):
    reps=sorted({min(orbit(word)) for word in FOUR if len(orbit(word))==4})
    unknown=sy.symbols("w:"+str(len(reps)))
    assert len(unknown)==18
    w={word:sy.S.Zero for word in product(range(4),repeat=4)}
    for word,value in list(zip(reps,unknown))+[((X,)+v,b) for v,b in f.items()]:
        for j,v in enumerate(orbit(word)):
            w[v]=I**j*value
    equations=[]
    for i,j in product(range(3),repeat=2):
        def sym(a,b):
            return w[i,j,a,b]+(w[i,j,b,a] if a!=b else 0)
        equations.extend((sym(2,2)-alpha*sym(2,3),
                          sym(0,0)-sym(1,2)+sym(1,3)-beta*sym(2,3),
                          sym(0,2)+sym(1,1)-gamma*sym(2,3)))
    matrix,right=sy.linear_eq_to_matrix(equations,unknown)
    reduced,pivots=matrix.row_join(sy.eye(matrix.rows)).rref()
    rank=matrix.rank()
    assert rank==18 and pivots[:18]==tuple(range(18))
    right=reduced[:,18:]*right
    compatibility=(1+I)*lam-(1-I)*alpha-I
    residual=[sy.expand(v) for v in right[rank:,:] if sy.expand(v)!=0]
    assert residual and all(sy.cancel(v/compatibility).is_number for v in residual)
    values=dict(zip(unknown,right[:rank,:]))
    lam0=(1+I)/2-I*alpha
    assert sy.expand(compatibility.subs(lam,lam0))==0
    u={(0,2):1,(1,1):1-lam}
    v={(1,2):1,(0,0):-lam}
    for h in range(3):
        for coeff in (u,v):
            assert sy.expand(sum(q*f[(h,)+m] for m,q in coeff.items()))==0
    value=sum(a*b*w[m+n] for m,a in u.items() for n,b in v.items())
    claimed=(1-I)*alpha*(alpha-1)*(alpha-(1+I)/2)*(alpha-(1-I)/2)
    assert sy.expand(value.subs(values).subs(lam,lam0)-claimed)==0
    assert {sy.expand(lam0.subs(alpha,(1+i*I)/2)) for i in (-1,1)}=={0,1}


def degree_four(f):
    words=list(FOUR)
    for t0 in (0,1):
        rows=[]
        for i in range(3):
            for left in product(range(3),repeat=i):
                for right in product(range(3),repeat=2-i):
                    for j in range(3):
                        data={left+(a,b)+right:int(f[j,a,b].subs(lam,t0))
                              for a,b in product(range(3),repeat=2)}
                        rows.append([data.get(m,0) for m in words])
        assert len(rows)==len(words)==81 and fmpq_mat(rows).rank()==64


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    symmetric_net()
    f=cubic()
    quartic(f)
    degree_four(f)
    print("PASS. Both nil contraction forms have rank two for every first-form AS coefficient.")


if __name__=="__main__":
    main()
