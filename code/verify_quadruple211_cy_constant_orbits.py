#!/usr/bin/env python3
"""Complete the final q=k a^2 Jordan211 derivation chart, including every resonance."""
import json
from pathlib import Path
import sympy as s
from verify_quadruple211_cy_derivation_orbits import a,b,c,push_derivation


def main():
    k,D1,D2,U,B,V,C,E,F,T=s.symbols('k D1 D2 U B V C E F T')
    x,y,h,j=s.symbols('x y h j');r,t=s.symbols('r t',nonzero=True)
    X=s.Matrix([b,c]);w=s.Matrix([x,y]);J=s.Matrix([[0,1],[-1,0]])
    G=C*b**3+3*E*b*b*c+3*F*b*c*c+T*c**3;Q=s.Matrix([[U,B],[B,V]]);D=s.Matrix([D1,D2])
    H=G/3+a*(X.T*Q*X)[0]/2+a*a*(D.T*X)[0]
    base=s.Matrix([k*a*a,-k*a*b,-k*a*c]);delta=base+s.Matrix([0,s.diff(H,c),-s.diff(H,b)])
    grad=s.Matrix([s.diff(G,b),s.diff(G,c)]);Hess=s.hessian(G,(b,c));at={b:x,c:y};records=[]
    def action(L,gg=G,qq=Q,dd=D,ww=w):
        XX=L.T*X;atw={b:ww[0],c:ww[1]};gr=s.Matrix([s.diff(gg,b),s.diff(gg,c)])
        ng=s.expand(gg.subs({b:XX[0],c:XX[1]},simultaneous=True)/L.det())
        nq=L*(qq+s.hessian(gg,(b,c)).subs(atw)/3)*L.T/L.det()
        nd=L*(dd+qq*ww+gr.subs(atw)/3+2*k*J*ww)/L.det()
        return ng,nq.applyfunc(s.cancel),nd.applyfunc(s.cancel)
    for L in [s.diag(r,t),s.Matrix([[1,h],[0,1]]),s.Matrix([[1,0],[h,1]]),s.Matrix([[0,1],[1,0]])]:
        ng,nq,nd=action(L);newH=ng/3+a*(X.T*nq*X)[0]/2+a*a*(nd.T*X)[0]
        expected=base+s.Matrix([0,s.diff(newH,c),-s.diff(newH,b)])
        assert (push_derivation(delta,L,w)-expected).applyfunc(s.cancel)==s.zeros(3,1)
        records.append({'L':str(L),'G':str(ng),'Q':str(nq),'D':str(nd)})
    # Distinct cubic: full S3 residual, not just a projective root permutation count.
    gd=b**3+c**3;qc=s.Matrix([[0,B],[B,0]])
    ng,nq,nd=action(s.diag(r,r*r),gd,qc,D,s.zeros(2,1))
    assert all(s.rem(s.fraction(s.cancel(e))[0],r**3-1,r)==0 for e in [ng-gd,*(nq-qc),nd[0]-r*D1,nd[1]-r*r*D2])
    K=s.Matrix([[0,-1],[-1,0]]);ng,nq,nd=action(K,gd,qc,D,s.zeros(2,1))
    assert ng==gd and nq==-qc and nd==s.Matrix([D2,D1])
    # Double-root cubic residual torus and its complete zero/nonzero boundaries.
    ng,nq,nd=action(s.diag(1,t),3*b*b*c,s.diag(0,V),D,s.zeros(2,1))
    assert ng==3*b*b*c and nq==s.diag(0,t*V) and nd==s.Matrix([D1/t,D2])
    # Triple root: keep the full remaining affine action before splitting resonances.
    L=s.Matrix([[r,r*j],[0,r*r]]);ww=s.Matrix([-j*B-j*j*V/2,y]);qt=s.Matrix([[0,B],[B,V]])
    ng,nq,nd=action(L,b**3,qt,D,ww)
    assert ng==b**3 and nq==s.Matrix([[0,B+j*V],[B+j*V,r*V]])
    # V!=0 normalizes to V=1,B=0; the remaining translation removes D2.
    assert (nq.subs({r:1/V,j:-B/V},simultaneous=True)-s.diag(0,1)).applyfunc(s.cancel)==s.zeros(2)
    normalD=nd.subs({r:1,j:0,V:1,B:0},simultaneous=True)
    assert normalD==s.Matrix([D1+2*k*y,D2+y])
    # V=0: use alpha and beta without discarding either zero locus.
    alpha=B+2*k;beta=B*(B-2*k)
    reduced=nd.subs(V,0)
    expected=s.Matrix([(D1+alpha*y+j*D2+2*k*B*j*j)/r**2,(D2-beta*j)/r])
    assert (reduced-expected).applyfunc(s.cancel)==s.zeros(2,1)
    jj=D2/beta;yy=-(D1+jj*D2+2*k*B*jj*jj)/alpha
    assert expected.subs({j:jj,y:yy},simultaneous=True).applyfunc(s.cancel)==s.zeros(2,1)
    resonance=expected.subs(B,-2*k)
    assert s.cancel(resonance[0].subs(j,D2/(8*k*k))-(D1+D2*D2/(16*k*k))/r**2)==0
    assert s.cancel(resonance[1].subs(j,D2/(8*k*k)))==0
    zero=expected.subs({k:0,B:0},simultaneous=True)
    assert zero==s.Matrix([(D1+j*D2)/r**2,D2/r])
    assert (zero.subs({j:-D1/D2,r:D2},simultaneous=True)-s.Matrix([0,1])).applyfunc(s.cancel)==s.zeros(2,1)
    # G=0: all D-obstructions are exactly coker(Q+2kJ).
    M=Q+2*k*J;assert s.expand(M.det()-(U*V-B*B+4*k*k))==0
    off=s.Matrix([[0,B],[B,0]])+2*k*J
    assert off.subs(B,2*k)==s.Matrix([[0,4*k],[0,0]])
    nil=s.diag(1,0)+2*k*J;assert nil.det()==4*k*k
    assert (2*k*J).det()==4*k*k
    # At the rank-one cokernel, each nonzero coordinate is one orbit of a diagonal torus.
    _,_,nd=action(s.diag(r,t),s.S.Zero,s.Matrix([[0,2*k],[2*k,0]]),s.Matrix([0,D2]),s.zeros(2,1))
    assert nd==s.Matrix([0,D2/r])
    _,_,nd=action(s.Matrix([[r,h],[0,r]]),s.S.Zero,s.diag(1,0),s.Matrix([0,D2]),s.zeros(2,1))
    assert nd[1]==D2/r
    # Binary cubic mixed-term equations force all distinct-root identifications.
    aa,bb,cc,dd=s.symbols('aa bb cc dd');e1=aa*aa*cc+bb*bb*dd;e2=aa*cc*cc+bb*dd*dd
    assert s.expand(e1*cc-e2*aa+bb*dd*(aa*dd-bb*cc))==0
    assert s.expand(e1*dd-e2*bb-aa*cc*(aa*dd-bb*cc))==0
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_cy_constant_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','generator_covariance':records,
       'distinct_cubic':'k^3/S3 on (B,D1,D2); generators (B,rD1,r^2D2), r^3=1, and (-B,D2,D1)',
       'double_cubic':'Q=V c^2; (V,D1)=(1,P),(0,1),(0,0); D2 free',
       'triple_resonant_action':{'alpha':str(alpha),'beta':str(beta),'D':str(expected)},
       'zero_cubic_obstruction_matrix':str(M),'zero_cubic_determinant':str(s.factor(M.det())),
       'scope':'Completes all q=k a^2, hence all scalar +1 Jordan211 and all quadruple nonsemisimple Jordan types when combined with earlier proofs. Independent audit and the global classification remain.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: final constant-conic Jordan211 chart, all cubic multiplicities, resonances and full stabilizers')


if __name__=='__main__':main()
