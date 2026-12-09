"""Squared support and a scaled residual at every balanced mixed ratio."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_flags import C,E,O,h,off,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,o,p,r,t,u,
)

q = sp.Symbol("q")
K = k+1
eta = (R**2+1)*K/2-R**2*k*q
den = q*eta+2*(R-1)*(k*q-eta/R)/K-1-(R-1)**2/R
time_squared = sp.factor((R-1)**2/den)


def check_moment():
    sub = {f:1,k:t*u-1,o:1,r:1}
    col = h.col_join(sp.Matrix([s0])).subs(sub,simultaneous=True)
    cc = C.subs(sub,simultaneous=True)
    seq = [sp.eye(5)[:,4],(E.inv()*col).applyfunc(sp.factor)]
    for _ in range(3):
        seq.append((E.inv()*(E.T*seq[-2]+cc*seq[-1])).applyfunc(sp.factor))
    M = (seq[0].T*E*seq[4]-seq[3].T*E*seq[1])[0]
    F = (beta*gamma*u**2+2*(R-1)*beta*(t*u-1)-2*(R-1)*gamma/R
         -(R-1)**2-t**2-(R-1)**2*t**2/R)
    target = (2*gamma+2*R**2*(t*u-1)*beta-(R**2+1)*t**2)**2/(R**3*(R-1))
    quotient = sp.factor((M-target)/F)
    assert sp.denom(quotient)==R**2*u**2*(R-1)**3


def scaled_residual(square):
    # Here the nine letters denote the original coefficients divided by t.
    mixed = sp.Matrix([1,k,1,1])
    signed = sp.diag(1,1,-1,-1)*mixed
    H = (sp.Matrix([q*k,eta,q,eta])-mixed)/K
    s = (q*eta-1)/K
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    M = S-sp.kronecker_product(off,off+sp.diag(q,eta))
    N = S-mixed*mixed.T/K
    delta = 1-R
    ul = square*(M*O.inv()*N+signed*H.T/delta)-O.T
    ur = M*O.inv()*H+signed*s/delta
    ll = signed.T*O.inv()*N+K*H.T/delta
    lr = square*((signed.T*O.inv()*H)[0]+K*s/delta)-delta
    return ul.row_join(ur).col_join(ll.row_join(sp.Matrix([[lr]])))


def check_scaling():
    vals = {f:1,o:1,r:1,beta:t**2*q/K,gamma:t**2*eta/K,u:K/t}
    def ev(mat):
        return mat.subs(vals,simultaneous=True)
    S = t*sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    col = ev(h.col_join(sp.Matrix([s0])))
    A = (S-ev(v)*ev(v).T/vals[u]).row_join(col[:4,:]).col_join(col.T)
    raw = (A-ev(C))*E.inv()*A-E.T
    scaled = scaled_residual(t**2)
    for row in range(5):
        for column in range(5):
            factor = t**3 if row<4 and column==4 else t if row==4 and column<4 else 1
            assert sp.factor(raw[row,column]-factor*scaled[row,column])==0
    assert sp.factor(scaled_residual(time_squared)[4,4])==0


if __name__=="__main__":
    check_moment()
    check_scaling()
    print("PASS: specialization-safe squared support and original balanced residual at every eigenvalue ratio")
