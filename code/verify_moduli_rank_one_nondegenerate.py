#!/usr/bin/env python3
"""Exact coefficient checks for the rank-one nondegenerate-pair source.

The manuscript proves irreducibility, the dimension bound, the square
obstructions and the T2 closure equality.  This script verifies the full
rank-one update/curvature identities, the etale-boundary derivative, and a
known all-parameter-AS T2 witness.  Finite calculations do not certify AS
regularity of arbitrary apolar candidates.
"""
import json
from itertools import product
import sympy as s
from verify_moduli_two_square_boundary import family, exact_top, gram_coefficients


def outer(Q, R):
    return s.Matrix(9, 1, list(Q)) * s.Matrix(1, 9, list(R))


def curvature(A):
    pairs = [(1, 2), (2, 0), (0, 1)]
    return s.Matrix(3, 3, lambda a, b:
        A[3*pairs[a][0]+pairs[b][1], 3*pairs[a][1]+pairs[b][0]]
        - A[3*pairs[a][0]+pairs[b][0], 3*pairs[a][1]+pairs[b][1]])


def zero(M):
    assert all(s.cancel(x) == 0 for x in M)

def poladj(Q, R):
    return (Q+R).adjugate()-Q.adjugate()-R.adjugate()


def witt_boundary():
    # The rank-three J0 branch: the derivative of adjugation is invertible.
    q = s.symbols('j00 j11 j22 j01 j02 j12')
    r = s.symbols('r00 r11 r22 r01 r02 r12')
    J = s.Matrix([[q[0],q[3],q[4]],[q[3],q[1],q[5]],[q[4],q[5],q[2]]])
    R = s.Matrix([[r[0],r[3],r[4]],[r[3],r[1],r[5]],[r[4],r[5],r[2]]])
    Ji=J.inv()
    zero(poladj(J,R)-J.det()*(s.trace(Ji*R)*Ji-Ji*R*Ji))
    # Inverse derivative: T=tr(J S)/(2 det J) J-J S J/det J.
    S=R
    inverse=s.trace(J*S)*J/(2*J.det())-J*S*J/J.det()
    zero(poladj(J,inverse)-S)
    # The rank-two J0 branch: the complete 2x2 block is allowed.
    a, lam, t, beta, b00, b01, b11 = s.symbols('a lambda t beta b00 b01 b11')
    B=s.Matrix([[b00,b01],[b01,b11]])
    Bt=B+beta*s.eye(2)
    Jt=s.diag(1,1,-t*lam**2)
    Rt=s.diag(Bt,-lam**2)
    L=s.diag(0,0,1)
    actual=-poladj(Jt,Rt)+t*Rt.adjugate()
    expected=s.diag(lam**2,lam**2,-s.trace(Bt)+t*Bt.det())
    zero(actual-expected)
    equation=s.trace(Bt)-t*Bt.det()-lam**2/(a+t*lam**2)
    assert s.diff(equation,beta).subs({t:0,beta:0}) == 2
    zero(s.Matrix([equation.subs({t:0,beta:0,b11:lam**2/a-b00})]))
    # Exact remainder of the inverse-curvature equation is the one scalar equation.
    zero(actual-lam**2*(Jt-a*L).inv()+equation*L)
    # General Witt Gram deformation and its inverse reconstruction formula.
    sv,h,d,f=s.symbols('s h d f')
    gram=s.Matrix([[sv,0,0],[0,t,1],[0,1,0]])
    assert gram.det() == -sv
    p=s.Matrix([h/sv,1,0]); b=s.Matrix([1,0,0])
    pair=s.Matrix.hstack(p,b).T*gram*s.Matrix.hstack(p,b)
    zero(pair-s.Matrix([[h*h/sv+t,h],[h,sv]]))
    assert s.cancel(pair.det()-sv*t) == 0
    # q-pairings (f L, J0, R) are covariant coordinates; inverse Gram gives A_t.
    v=s.Matrix(s.symbols('v0:3'));w=s.Matrix(s.symbols('w0:3'))
    zero(s.Matrix([(v.T*gram.inv()*w)[0]
                   -(v[0]*w[0]/sv+v[1]*w[2]+v[2]*w[1]-t*v[2]*w[2])]))
    return {'rank_three_J0_adjugate_derivative_and_inverse':True,
            'rank_two_J0_full_symmetric_B':True,
            'witt_gram_determinant':'-s',
            'p_b_gram_determinant':'s*t',
            'rank_two_scalar_etale_derivative':2,
            'finite_dual_openness':'proved from a finite-degree full-rank relation matrix in the manuscript'}


def universal():
    q = s.symbols('j00 j11 j22 j01 j02 j12')
    J = s.Matrix([[q[0], q[3], q[4]],
                  [q[3], q[1], q[5]],
                  [q[4], q[5], q[2]]])
    sv, h, f, d, lam = s.symbols('s h f d lambda')
    ell = s.Matrix([0, 0, 1]); L = ell*ell.T
    delta = d*sv-h*h
    P = J+sv*L
    j = J.det(); Ji = J.inv(); u = Ji*ell
    tau = (ell.T*u)[0]; kappa = sv*sv-h*f
    polar = (P+L).adjugate()-P.adjugate()-L.adjugate()
    A0 = (sv*outer(P,P)-h*f*(outer(P,L)+outer(L,P))
          +d*f*f*outer(L,L))/delta
    # This is the adj(R) required by curvature(A0+R^2)=lambda^2 J^-1.
    required = -lam*lam*Ji-sv*P.adjugate()/delta+h*f*polar/delta
    compact_a = -lam*lam-j*(sv+kappa*tau)/delta
    compact_b = j*kappa/delta
    zero(curvature(A0)-lam*lam*Ji-required)
    zero(required-compact_a*Ji-compact_b*u*u.T)
    zero(P.adjugate()-j*((1+sv*tau)*Ji-sv*u*u.T))
    # Determinant and inverse of the symmetric rank-one update.  The
    # adjugate of an invertible R then lies in span(J,L).
    aa, bb = s.symbols('a b')
    B = aa*Ji+bb*u*u.T
    zero(s.Matrix([B.det()-aa**2*(aa+bb*tau)/j]))
    inverse = (J-bb*L/(aa+bb*tau))/aa
    zero(B*inverse-s.eye(3))
    dsol = (h*h-j*(sv+kappa*tau)/(lam*lam))/sv
    zero(s.Matrix([(compact_a.subs(d,dsol))]))
    # s=0, h != 0: E=0 gives lambda^2 h+j f tau=0.
    jt, tt = s.symbols('j tau')
    equation = lam*lam*(d*sv-h*h)+jt*(sv+(sv*sv-h*f)*tt)
    derivative = s.diff(equation,h).subs(sv,0)
    zero(s.Matrix([(derivative+lam*lam*h).subs(jt*f*tt,-lam*lam*h)]))
    return {'full_symmetric_J': True,
            'curvature_and_rank_one_update': True,
            'adjugate_formula': 'adj(R)=a J^-1+b (J^-1 ell)(J^-1 ell)^t',
            'determinant': 'a^2(a+b tau)/det(J)',
            's_zero_etale_derivative': '-lambda^2 h'}


def witness():
    one = s.S.One
    q4,M = exact_top(family(one,one,one,one,one))
    _,_,_,f,h,p,d = gram_coefficients(one,one,one,one,one)
    sv=p+1; delta=d*sv-h*h
    J=-s.eye(3); ell=s.Matrix([0,0,1]); L=ell*ell.T
    P=J+sv*L; R=s.diag(1,-1,0)/s.sqrt(2)
    assert [f,h,sv,d,delta] == list(map(s.Rational,
          ['-4/13','1/13','3/13','9/13','2/13']))
    A=s.Matrix(9,9,lambda a,b: sum(
        M[4*(i+1)+(j+1),4*(k+1)+(l+1)]
        for i,j in [(a//3,a%3),(a%3,a//3)]
        for k,l in [(b//3,b%3),(b%3,b//3)])/4)
    model=(sv*outer(P,P)-h*f*(outer(P,L)+outer(L,P))
           +d*f*f*outer(L,L))/delta+outer(R,R)
    zero(A-model)
    zero(curvature(A)-J.inv())
    j=J.det(); u=J.inv()*ell; tau=(ell.T*u)[0]
    kappa=sv*sv-h*f
    aa=-1-j*(sv+kappa*tau)/delta; bb=j*kappa/delta
    assert aa == 0 and bb == -s.Rational(1,2)
    zero(R*u); zero(R.adjugate()-bb*u*u.T)
    # Recreate all 256 quartic coefficients from the source data.
    def phi(w):
        n=w.count(0); v=[i-1 for i in w if i]
        if n==4:return d
        if n==3:return h*int(v[0]==2)
        if n==2:return P[v[0],v[1]]
        if n==1:
            pos=w.index(0); v=[i-1 for i in w[pos+1:]+w[:pos]]
            return f*int(v==[2,2,2])+s.LeviCivita(*v)
        i,j,k,l=v
        return model[3*i+j,3*k+l]+model[3*i+l,3*j+k]-model[3*i+k,3*j+l]
    zero(M-s.Matrix(16,16,lambda a,b:phi([a//4,a%4,b//4,b%4])))
    return {'T2_parameters':[1,1,1,1,1],
            'J':'-I3','s':'3/13','h':'1/13','f':'-4/13',
            'd':'9/13','pair_gram_determinant':'2/13',
            'R':'diag(1,-1,0)/sqrt(2)',
            'all_256_coefficients':True,
            'regularity_input':'all-parameter two-square theorem, not this finite check'}


if __name__ == '__main__':
    print(json.dumps({'status':'PASS','universal':universal(),'witness':witness(),
        'witt_boundary':witt_boundary(),
        'scope':'Exact identities only; irreducible-source dimension and T2 closure use the manuscript proof.'},
        ensure_ascii=False,indent=2))
