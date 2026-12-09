"""Invariant isotropic flags for the nonzero-self-pairing split rank-two charts."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    residual,kernel,reduce_matrix,exact,R,beta,gamma,f,k,o,r,t,u,
)
from verify_scalar_minus_zero_rank_five_complement_pure import J

off = sp.Matrix([[0,1],[1,0]])
delta = 1-R
v = sp.Matrix([f,k,o,r])
j = sp.diag(1,1,-1,-1)*v
e = sp.Matrix([beta*k,gamma*f,beta*r,gamma*o])
h = e-t*v/u
s0 = beta*gamma*u-t**2/u
O = sp.diag(1,R,1,R)*J
E = sp.diag(O,delta)
C4 = sp.kronecker_product(off,t*off+u*sp.diag(beta,gamma))-v*v.T/u
C = C4.row_join(h-j).col_join((h-j).T.row_join(sp.Matrix([[s0-u]])))
Omega = sp.zeros(5).row_join(E).col_join((-E.T).row_join(sp.zeros(5)))


def companion(E0, C0):
    return sp.zeros(5).row_join(sp.eye(5)).col_join((E0.inv()*E0.T).row_join(E0.inv()*C0))


def cyclic_space(B, first):
    columns = first
    while columns.cols < B.rows:
        new = B*columns[:,-1]
        trial = columns.row_join(new)
        if trial.rank()==columns.cols:
            return columns
        columns = trial
    return columns


def trace_numerator(E0, cols, v0, self_pair):
    X = cols[:5,:]
    EY = E0*cols[5:,:]
    # det with row j replaced by row i of EY yields entry ij times det(X).
    row3 = X.copy()
    row3[3,:] = EY[0,:]
    row2 = X.copy()
    row2[2,:] = EY[1,:]
    return row3.det()-row2.det()+(v0[0]*v0[3]-v0[1]*v0[2])*X.det()/self_pair


def lifts(B, omega, L, eigenvalue, E0, v0, self_pair):
    """Basis of possible last columns modulo L, before the open projection test."""
    n = B.rows
    annihilator = sp.Matrix.hstack(*L.T.nullspace()).T
    eq = (L.T*omega).col_join(annihilator*(B-eigenvalue*sp.eye(n)))
    if L.cols==4:
        last = sp.Matrix([[trace_numerator(E0,L.row_join(sp.eye(n)[:,i]),v0,self_pair)
                           for i in range(n)]])
        eq = eq.col_join(last)
    solution = eq.nullspace()
    if not solution:
        return sp.zeros(n,0)
    augmented = L.row_join(sp.Matrix.hstack(*solution))
    new = [pos for pos in augmented.rref()[1] if pos>=L.cols]
    return augmented[:,new]


def check_native():
    # Compute both native diagonal blocks on the five directions before taking the pivot.
    from itertools import combinations_with_replacement
    from verify_scalar_minus_zero_rank_five_complement_jordan_final import cross,pairs,variables
    forms = []
    for x,y in cross:
        mat = sp.zeros(4)
        mat[x,y] = mat[y,x] = 1
        forms.append(mat)
    forms.extend((sp.diag(sp.zeros(2),off),sp.diag(off,sp.diag(beta,gamma))))
    B = sp.Matrix([[m[x,y] for m in forms] for x,y in pairs])
    coeff = sp.zeros(6)
    for sym,(x,y) in zip(variables,combinations_with_replacement(range(6),2)):
        coeff[x,y] = coeff[y,x] = kernel.get(sym,sym)
    tensor = B*coeff*B.T
    def val(i,j,k,l):
        return tensor[pairs.index(tuple(sorted((i,j)))),pairs.index(tuple(sorted((k,l))))]
    skew = cross+[(0,1)]
    curv = sp.Matrix([[val(i,l,j,k)-val(i,k,j,l) for k,l in skew] for i,j in skew])
    D0 = coeff[:5,:5]-coeff[:5,5]*coeff[5,:5]/u
    assert (D0-C-curv).applyfunc(sp.cancel).is_zero_matrix
    assert (D0[:,4]-h.col_join(sp.Matrix([s0]))).applyfunc(sp.cancel).is_zero_matrix
    K = companion(E,C)
    assert (K.T*Omega*K+Omega).applyfunc(sp.cancel).is_zero_matrix
    v1 = O.inv().T*j
    v2 = O.inv()*h
    F = (v1.T*h)[0]+u*s0/delta-delta
    G = (v1.T*C4*v2)[0]-s0*(v1.T*j)[0]/delta+u*(h.T*v2)[0]/delta
    exact((R-1)*F,delta**2+t**2+delta**2*(f*r+k*o)*t/(R*u)
          -beta*gamma*u**2-2*(R-1)*beta*k*r+2*(R-1)*gamma*f*o/R)
    exact(G,t*(R-1)*(R+1)*(k*o-f*r)*(k*o+f*r-t*u)/(R**2*u**2))


def check_flag():
    # A real rational example with u=1 from the same-row native chart at R=2.
    from verify_scalar_minus_zero_rank_five_complement_rank_one import a,b,c,d,g,i,l,m,p
    vals = {R:2,beta:1,gamma:1,f:0,k:0,o:1,r:1,u:1,t:0,
            a:0,b:0,c:-1,d:0,g:0,i:2,l:3,m:1,p:-1}
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    D0 = (S-v*v.T/u).row_join(h).col_join(h.T.row_join(sp.Matrix([s0])))
    D0 = D0.subs(vals,simultaneous=True)
    ee = E.subs(vals,simultaneous=True)
    om = Omega.subs(vals,simultaneous=True)
    vv = v.subs(vals,simultaneous=True)
    K = companion(ee,C.subs(vals,simultaneous=True))
    T = ee.inv()*D0
    graph = sp.eye(5).col_join(T)
    assert K*graph==graph*T
    W = cyclic_space(K,graph[:,4])
    assert W.cols < 5 and (W.T*om*W).is_zero_matrix
    assert graph.row_join(W).rank()==5
    # Follow a flag inside this known graph. Eigenvectors in each quotient suffice.
    while W.cols<5:
        X = W[:5,:]
        annihilator = sp.Matrix.hstack(*X.T.nullspace()).T
        for eig in T.eigenvals():
            for vec in (annihilator*(T-eig*sp.eye(5))).nullspace():
                if X.row_join(vec).rank()>X.cols:
                    cand = lifts(K,om,W,eig,ee,vv,1)
                    assert W.row_join(cand).row_join(graph*vec).rank()==W.cols+cand.cols
                    W = W.row_join(graph*vec)
                    break
            else:
                continue
            break
        else:
            raise AssertionError("no invariant extension inside the known graph")
    assert trace_numerator(ee,W,vv,1)==0
    assert ee*W[5:,:]*W[:5,:].inv()==D0


if __name__=="__main__":
    check_native()
    check_flag()
    print("PASS: native symmetric pivot, anti-symplectic companion, parameter restrictions and complete flag recovery")
