"""The negative mixed ratio is impossible when both pairings are nonzero."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,o,p,r,t,u,
)

base = {R:-1,f:1,k:-1,o:1,r:1}
xi = sp.Symbol("xi")


def check_moment():
    ee,cc = E.subs(base),C.subs(base)
    last = h.col_join(sp.Matrix([s0])).subs(base)
    seq = [sp.eye(5)[:,4],(ee.inv()*last).applyfunc(sp.factor)]
    for _ in range(3):
        seq.append((ee.inv()*(ee.T*seq[-2]+cc*seq[-1])).applyfunc(sp.factor))
    moment = (seq[0].T*ee*seq[4]-seq[3].T*ee*seq[1])[0]
    F = beta*gamma*u**2+4*beta-4*gamma-4-t**2
    quotient = sp.factor((moment-2*(gamma-beta)**2)/F)
    expected = -((beta*gamma*u**2-t**2-u**2)**2+4*u**2)/(8*u**2)
    assert sp.factor(quotient-expected)==0
    assert sp.factor(moment-2*(gamma-beta)**2-F*quotient)==0


def check_residual():
    sub = {**base,t:xi-1/xi,beta:(xi+1/xi)/u,gamma:(xi+1/xi)/u}
    def ev(mat):
        return mat.subs(sub,simultaneous=True).applyfunc(sp.factor)
    ee,cc,vv,col = ev(E),ev(C),ev(v),ev(h.col_join(sp.Matrix([s0])))
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    A = (S-vv*vv.T/u).row_join(col[:4,:]).col_join(col.T)
    Z = (A-cc)*ee.inv()*A-ee.T
    for j,total,delta in [(2,c+d,l-m),(3,d+i,m-p)]:
        assert sp.factor(xi*Z[4,j]-(-xi*total+xi*delta+1))==0
        assert sp.factor(u*xi*Z[j,4]/2-(-total+xi**2*delta+xi))==0
    simplified = {c:-d,i:-d,l:m-1/xi,p:m+1/xi}
    diff = u*xi*(Z[3,3]-Z[2,2])
    assert sp.factor(diff.subs(simplified,simultaneous=True)-2*u*(xi-1/xi))==0


if __name__=="__main__":
    check_moment()
    check_residual()
    print("PASS: nonzero self and cross pairings exclude negative mixed ratio for every eigenvalue ratio")
