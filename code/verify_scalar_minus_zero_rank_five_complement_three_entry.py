"""Complete nonresonant three-entry conics; the zero cross-pairing branch is empty."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_flags import C,E,Omega,companion,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,beta,gamma,a,b,f,g,k,o,r,t,u,exact,
)

support = {f:1,k:0,o:1,r:1}
lam = sp.Symbol("lam")


def factors(M):
    return M.applyfunc(sp.factor)


def field_data(values):
    sub = {**support,**values}
    ep = factors(E.subs(sub,simultaneous=True))
    cp = factors(C.subs(sub,simultaneous=True))
    col = factors(h.col_join(sp.Matrix([s0])).subs(sub,simultaneous=True))
    return ep,cp,col


def orbit(ep,cp,col,last):
    K = factors(ep.inv()*ep.T)
    N = factors(ep.inv()*cp)
    seq = [sp.eye(5)[:,4],factors(ep.inv()*col)]
    while len(seq)<=last:
        seq.append(factors(K*seq[-2]+N*seq[-1]))
    return seq


def moment(values):
    ep,cp,col = field_data(values)
    seq = orbit(ep,cp,col,4)
    return sp.factor((seq[0].T*ep*seq[4]-seq[3].T*ep*seq[1])[0])


def known_action(ep,seq,col,uu,n):
    vv = v.subs(support)
    A = sp.Matrix.hstack(*[vv0[:4,:] for vv0 in seq[1:n+1]])
    Y = sp.Matrix.hstack(*[factors((ep*seq[j+1])[:4,:]+vv*(vv.T*seq[j][:4,:])[0]/uu
                                   -col[:4,:]*seq[j][4]) for j in range(1,n+1)])
    return A,Y


def zero_cross():
    bv = 2*(R-1)/(R*u**2)+(R-1)**2/(gamma*u**2)
    source = {t:0,beta:bv}
    num = (gamma*u)**2-2*R*(R-1)*gamma-R**2*(R-1)**2
    exact(moment(source),4*num/(R**3*u**2*(R-1)))
    gv = R*(R-1)*(lam**2-1)/2
    uv = 2*lam/(lam**2-1)
    data = {t:0,gamma:gv,u:uv,beta:bv.subs({gamma:gv,u:uv},simultaneous=True)}
    ep,cp,col = field_data(data)
    X,Y = known_action(ep,orbit(ep,cp,col,4),col,uv,3)
    rows = X.T.row_join(Y.T)
    piv = [0,2,3]
    expected = [(R-1)*(lam**2-1)/2,-lam*(R-1)*(lam**2-1)/2,
                -(R-1)**2*(lam**2-1)**2/(2*R**2)]
    for j,q in enumerate(piv):
        if rows[j,q]==0:
            rows.row_swap(j,next(z for z in range(j+1,3) if rows[z,q]!=0))
        exact(rows[j,q],expected[j])
        rows[j,:] = factors(rows[j,:]/rows[j,q])
        for i in range(3):
            if i!=j:
                rows[i,:] = factors(rows[i,:]-rows[i,q]*rows[j,:])
    coeff = rows[:,1]
    target = rows[:,4:].T
    S = sp.zeros(4)
    S[1,1] = g
    for n,j in enumerate(piv):
        S[j,1] = S[1,j] = sp.factor(target[1,n]-coeff[n]*g)
    for i in piv:
        for n,j in enumerate(piv):
            S[i,j] = sp.factor(target[i,n]-coeff[n]*S[i,1])
    exact(S[0,3]-S[1,2],-1/uv)


def unit_cross():
    tv = 1/u
    bp = 2*(R-1)/(R*u**2)+((R-1)**2+(R**2-R+1)/(R*u**2))/(gamma*u**2)
    expected = (2*gamma*u**2-R**2-1)**2/(R**3*u**4*(R-1))
    exact(moment({t:tv,beta:bp}),expected)
    # gamma=0 requires R*(R-1)^2*u^2+R^2-R+1=0 from the internal equation.
    without = sp.fraction(sp.cancel(moment({t:tv,gamma:0})-expected.subs(gamma,0)))[0]
    assert sp.rem(without,R*(R-1)**2*u**2+R**2-R+1,u)==0

    H = R**2+1
    L = (R-1)**2*u**2-1
    gv = H/(2*u**2)
    ep,cp,col = field_data({t:tv,gamma:gv,beta:bp.subs(gamma,gv)})
    seq = orbit(ep,cp,col,4)
    X,Y = known_action(ep,seq,col,u,2)
    exact(X[2:,:].det(),-(R-1)*H/(2*R**2*u**3))
    right = factors(X[2:,:].inv())
    Z = factors(X[:2,:]*right)
    Y = factors(Y*right)
    K = sp.Matrix([[a,b],[b,g]])
    V0 = factors(Y[:2,:]-K*Z)
    lower = factors(Y[2:,:]-V0.T*Z)
    assert factors(lower-lower.T).is_zero_matrix
    S = K.row_join(V0).col_join(V0.T.row_join(lower))
    av = 1/u-4*g*L/H**2
    exact(S[0,3]-S[1,2],R*(a-av))
    S = factors(S.subs(a,av))

    # The three known graph columns span an invariant space. Thus the bilinear
    # residual Omega(graph, P*graph) only needs the complementary 2 by 2 block.
    X0 = sp.Matrix.hstack(*seq[:3])
    coords = factors(X0[2:,:].inv()*seq[3][2:,:])
    assert factors(X0*coords-seq[3]).is_zero_matrix
    assert factors(sp.Matrix.hstack(*seq[1:4])*coords-seq[4]).is_zero_matrix
    vv = v.subs(support)
    A0 = (S-vv*vv.T/u).row_join(col[:4,:]).col_join(col.T)
    eq = u*(R**2-1)*(H**2*b**2+4*L*g**2)+H**3*b+2*H**2*g
    block = (factors(((A0-cp)*ep.inv())[:2,:])*A0[:,:2]-ep.T[:2,:2]).applyfunc(sp.factor)
    for entry,target in zip(block,[4*L*eq/(u*(R-1)*H**4),0,0,eq/(u*(R-1)*H**2)]):
        exact(entry,target)
    con = sp.Matrix([[u*(R**2-1)*H**2,0,H**3/2],[0,4*u*(R**2-1)*L,H**2],
                     [H**3/2,H**2,0]])
    exact(con.det(),-u**3*(R-1)**3*(R+1)*H**6)


if __name__=="__main__":
    zero_cross()
    unit_cross()
    print("PASS: zero branch impossible; exact three-entry conic over every nonresonant ratio")
