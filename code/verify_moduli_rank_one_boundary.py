#!/usr/bin/env python3
"""Independent QQ(t)/QQ checks for the rank-one to rank-two curve."""
import sys
sys.dont_write_bytecode = True
from itertools import product
import sympy as s
from verify_moduli_center_square_zero import TRIPLES, tensor, curvature, fcol, epsilon

from moduli_tangent import build_tangent_data, rank_minor


def main():
    t=s.symbols('t')
    coeff={u:s.Integer(0) for u in TRIPLES}
    coeff.update({(0,0,0):t, (0,0,2):t, (0,1,1):1, (0,2,2):1,
                  (1,1,1):2, (1,1,2):1, (2,2,2):7})
    F=tensor(coeff)
    H=s.diag(1,t,0)
    lam=s.Integer(1)
    g=s.Matrix([1/(t-1),0,3])
    h=H*g
    P=s.Matrix(3,3,lambda i,j:sum(h[a]*F[a,i,j] for a in range(3)))
    d=(g.T*H*g)[0]
    K=curvature(F,H)
    assert all(s.expand(e)==0 for e in K-(t-1)*H)
    D=P.row_join(lam*s.eye(3)).col_join((lam*s.eye(3)).row_join(K))
    assert s.factor(D.det())==-(t-1)**2
    assert D.inv()[:3,:3].applyfunc(s.cancel)==H
    Fi=s.Matrix([[F[a,i,j] for a in range(3)] for i,j in [(1,1),(0,1),(0,2)]])
    assert s.factor(Fi.det())==1-t
    assert s.factor((s.eye(3)-P*H).det())==1/(t-1)**2

    def top(word):
        nz=word.count(0)
        if nz==4: return d
        if nz==3: return g[next(a for a in word if a)-1]
        if nz==2:
            ij=[a-1 for a in word if a]
            return P[ij[0],ij[1]]
        if nz==1:
            q=word.index(0)
            w=tuple(a-1 for a in word[q+1:]+word[:q])
            return F[w]+lam*epsilon(w)
        i,j,k,l=(a-1 for a in word)
        return ((fcol(F,i,j).T*H*fcol(F,k,l))[0]
                +(fcol(F,i,l).T*H*fcol(F,j,k))[0]
                -(fcol(F,i,k).T*H*fcol(F,j,l))[0])

    words=list(product(range(4),repeat=4))
    assert all(s.cancel(top(w)-top(w[1:]+w[:1]))==0 for w in words)
    M=s.Matrix(16,16,lambda a,b:top((int(a)//4,int(a)%4,int(b)//4,int(b)%4)))
    basis=s.zeros(16,6)
    for i in range(3): basis[i+1,i]=1
    for a,(j,k) in enumerate([(2,3),(3,1),(1,2)]):
        basis[4*j+k,a+3]=s.Rational(1,2)
        basis[4*k+j,a+3]=-s.Rational(1,2)
    R=M*basis
    assert (basis.T*M*basis-D).applyfunc(s.cancel)==s.zeros(6)
    assert (M-R*D.inv()*R.T).applyfunc(s.cancel)==s.zeros(16)
    print('PASS: exact QQ(t) cyclic top and Schur rank-six identity')
    print('det D =',s.factor(D.det()),'; K=(t-1)H; H=diag(1,t,0)')
    R0=R.subs(t,0)
    assert R0.rank()==6
    data=build_tangent_data(R0)
    checks={name:rank_minor(data[name]) for name in ['mu','theta','orbit']}
    assert [checks[name]['rank'] for name in ['mu','theta','orbit']]==[44,39,15]
    assert data['theta']*data['orbit']==s.zeros(80,16)
    print('PASS: endpoint exact QQ ranks mu=44, Theta=39, orbit=15')
    for name,info in checks.items():
        print(name,info)


if __name__=='__main__': main()
