"""Verify the complete sign-two-plane mixed-rank-four chart with nonsingular P."""

from functools import cache
from itertools import combinations, product

import sympy as sp

from verify_semisimple_direct330_balanced_involution22 import J, kron, zero


P = sp.Matrix([[0,1],[1,0]])
Z = sp.diag(1,0)
u,v,t,z,h,w,a,delta = sp.symbols("u v t z h w a D")
X = sp.Matrix([[u,t],[t,v]])
Y = sp.Matrix([[z,h],[h,w]])
Q = kron(X,J)+kron(J,Y)
R = -kron(X,J)+kron(J,Y)
T = kron(J,J)
order = [0,1,4,5,2,3,6,7]


def cross(k,l):
    return kron(J,k)-kron(P,l)


def odd(k,l):
    c = cross(k,l)
    return Q.row_join(c).col_join((-c.T).row_join(R))


def signed_native(k,l):
    """Start from UUVV and UVUV entries and compare their signed rotations."""
    g = kron(J,k)+kron(P,l)
    top = {}
    for i,j,m,n in product(range(2),repeat=4):
        for word,val in [((i,m,j+2,n+2),g[2*i+j,2*m+n]),
                         ((i,j+2,m,n+2),Q[2*i+j,2*m+n]),
                         ((i,j,m,n),J[i,j]*P[m,n]+P[i,j]*J[m,n]),
                         ((i+2,j+2,m+2,n+2),k[i,j]*l[m,n]+l[i,j]*k[m,n])]:
            for _ in range(4):
                assert sp.expand(top.setdefault(word,val)-val) == 0
                val *= -1 if word[-1]<2 else 1
                word = (word[-1],)+word[:-1]
    mixed = [(i,j) for i in (0,1) for j in (2,3)]
    pairs = mixed+[q[::-1] for q in mixed]
    zero(sp.Matrix([[top.get(i+j,0) for j in pairs] for i in pairs])-odd(k,l))
    return top


def schur(k,l):
    c = cross(k,l)
    return (delta*R+c.T*T*R*T*c).applyfunc(sp.expand)


def active():
    for k,l in [(sp.eye(2),sp.diag(a,-a)),(P,Z),(Z,P),(sp.eye(2)+J,a*(sp.eye(2)-J))]:
        signed_native(k,l)
        d = sp.expand((k+l).det())
        assert sp.expand((k-l).det()-d) == 0
        e = schur(k,l)
        assert sp.expand(e[0,1]+u*(delta+d)) == sp.expand(e[2,3]+v*(delta+d)) == 0
        f = e.subs(delta,-d)
        if k==sp.eye(2):
            assert sp.expand(f[0,2]+(a-1)*(a+1)*(w-z)) == 0
            assert sp.expand(f[0,3]+2*(a+1)*(a*t+h)) == 0
            zero(f.subs({w:z,h:-a*t}))
        elif k==P:
            assert sp.expand(f[1,3]-2*w)==0
            zero(f.subs({w:0,z:t}))
        elif k==Z:
            assert sp.expand(f[0,2]-(2*t+w))==0
            assert sp.expand(f[0,3]+f[1,2]-4*h)==0
            zero(f.subs({w:-2*t,h:0}))
        else:
            m = sp.linear_eq_to_matrix([f[i,j] for i,j in [(0,2),(0,3),(1,2),(1,3)]],(z,h,w,t))[0]
            assert sp.factor(m.det()) == -256*a**2*(a**2+1)**3


def pfaffians(k,l):
    f = odd(k,l)
    @cache
    def pf(s):
        if not s:
            return sp.S.One
        return sp.expand(sum((-1)**j*f[s[0],i]*pf(tuple(x for x in s[1:] if x!=i))
                             for j,i in enumerate(s[1:])))
    return {pf(s) for s in combinations(range(8),6)}


def contains(polys,expr):
    e = sp.expand(expr)
    assert e in polys or -e in polys


def boundary():
    k,l = sp.eye(2),sp.diag(1,-1)
    polys = pfaffians(k,l)
    for e in [2*(h+t)**2,2*(u*v-z*z),2*(u*v-w*w),2*u*(z-w),2*v*(z-w)]:
        contains(polys,e)
    fs = odd(k,l)[order,order].subs({v:0,z:0,w:0,h:-t})
    n = fs[:4,4:]
    zero(n[[0,3],:])
    assert n[1,3]==n[2,0]==2

    # In isotropic letters, K+L and K-L are the two ordered monomials.
    k = sp.Matrix([[0,sp.I],[1,0]])
    l = sp.Matrix([[0,sp.I],[-1,0]])
    signed_native(k,l)
    polys = pfaffians(k,l)
    d = X.det()-Y.det()
    for e in [(h+t)*d, (h+t)*(d-4*sp.I),(h-t)*d,(h-t)*(d-4*sp.I),
              2*(sp.I*u*v+w*z),-2*sp.I*(-sp.I*u*v+w*z),2*(1+sp.I)*u*z,2*(1+sp.I)*v*w]:
        contains(polys,e)
    f = odd(k,l)[order,order]
    for sub,transpose in [({v:0,z:0,h:0,t:0},False),({u:0,w:0,h:0,t:0},True)]:
        n = f[:4,4:].subs(sub)
        if transpose:
            n = n.T
            zero(n[[1,3],:])
            assert n[[0,2],[1,3]].det() != 0
        else:
            zero(n[[0,2],:])
            assert n[[1,3],[0,2]].det() != 0


if __name__=="__main__":
    active()
    boundary()
    print("PASS nonsingular pure factor: native signed flattenings, both Klein charts, one-letter PBW chart, conjugate pencils and singular-cross Pfaffians")
