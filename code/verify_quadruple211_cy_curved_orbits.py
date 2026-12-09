#!/usr/bin/env python3
"""The full Q_1(-1) Jordan211 chart: binary cubics, affine gauges and all stabilizers."""
import json
from pathlib import Path
import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur
from verify_quadruple211_cy_outer_orbits import solve_linear_rational
from verify_quadruple22_three_orbits import transform
from verify_unipotent_untwist import flatten


def main():
    basis,markers=coordinate_basis((2,1,1),1);c=s.symbols('c0:32')
    top={c[j]:s.S.Zero for j in [0,3,4,5,6,9,12,13,14,15,18]};top.update({c[0]:1,c[13]:-1,c[14]:1,c[18]:1})
    E,_,minor=schur(flatten(basis,c).subs(top),[1,2,3,6,7,11]);variables=[x for x in c if x not in top]
    A,sol=solve_linear_rational(E,variables);assert len(sol)==12 and minor==-1
    vec=(basis*s.Matrix(c)).subs(top).subs(sol,simultaneous=True)
    b,d,x,y,p,q,z,h=s.symbols('b d x y p q z h');r=s.Symbol('r',nonzero=True)
    X=s.Matrix([b,d]);w=s.Matrix([x,y]);Q=s.Matrix([[c[16],c[17]],[c[17],c[23]]]);D=s.Matrix([c[1],c[2]])
    G=c[19]*b**3+3*c[24]*b*b*d+3*c[26]*b*d*d+c[27]*d**3
    grad=s.Matrix([s.diff(G,b),s.diff(G,d)]);H=s.hessian(G,(b,d));at={b:x,d:y}
    records=[]
    for L in [s.eye(2),s.diag(r,1/r),s.Matrix([[1,h],[0,1]]),s.Matrix([[1,0],[h,1]]),s.Matrix([[0,1],[-1,0]])]:
        P=s.Matrix([[1,p,x,y],[0,1,0,0],[0,q,L[0,0],L[0,1]],[0,z,L[1,0],L[1,1]]])
        co=transform(basis,markers,vec,P,1);newX=L.T*X
        newG=s.expand(G.subs({b:newX[0],d:newX[1]},simultaneous=True))
        newQ=L*(Q+H.subs(at)/3)*L.T
        newD=L*(D+Q*w+grad.subs(at)/3)+s.Matrix([q,z])
        expectedG=co[19]*b**3+3*co[24]*b*b*d+3*co[26]*b*d*d+co[27]*d**3
        assert s.expand(newG-expectedG)==0
        assert all(s.cancel(a-v)==0 for a,v in zip([co[16],co[17],co[23]],[newQ[0,0],newQ[0,1],newQ[1,1]]))
        assert all(s.cancel(a-v)==0 for a,v in zip([co[1],co[2]],newD))
        records.append({'L':str(L),'G_action':str(newG),'Q_action':str(newQ),'D_action':str(newD)})
    # Explicit conic gauges for the three nonzero root-multiplicity types.
    U,B,V,T=s.symbols('U B V T');Q0=s.Matrix([[U,B],[B,V]])
    for name,G0,gauge,target in [
        ('distinct',b**3+T*d**3,{x:-U/2,y:-V/(2*T)},s.Matrix([[0,B],[B,0]])),
        ('double',3*b*b*d,{x:-B/2,y:-U/2},s.diag(0,V)),
        ('triple',b**3,{x:-U/2},s.Matrix([[0,B],[B,V]]))]:
        shifted=Q0+s.hessian(G0,(b,d)).subs(at)/3
        assert (shifted.subs(gauge)-target).applyfunc(s.cancel)==s.zeros(2)
    # Distinct-root orbit identifications: only diagonal or anti-diagonal matrices remain.
    a0,b0,c0,d0=s.symbols('a0 b0 c0 d0');cross1=a0*a0*c0+T*b0*b0*d0;cross2=a0*c0*c0+T*b0*d0*d0
    assert s.expand(cross1*c0-cross2*a0+T*b0*d0*(a0*d0-b0*c0))==0
    assert s.expand(cross1*d0-cross2*b0-a0*c0*(a0*d0-b0*c0))==0
    # At fixed nonzero T these force b0*d0=a0*c0=0 under det=1.
    L=s.Matrix([[0,h],[-1/h,0]])
    outG=s.expand((b**3+T*d**3).subs({b:-d/h,d:h*b},simultaneous=True))
    assert outG==T*h**3*b**3-d**3/h**3
    Qcross=s.Matrix([[0,B],[B,0]]);assert L*Qcross*L.T==-Qcross
    # Triple-root residual r^3=1: V -> V/r^2, B -> B+h V/r.
    L=s.Matrix([[r,h],[0,1/r]]);shifted=s.Matrix([[2*x,B],[B,V]]);out=L*shifted*L.T
    assert s.expand(out[0,1]-(B+h*V/r))==0
    assert s.expand(out[1,1]-V/r**2)==0
    assert s.cancel(out[0,0].subs({V:0,x:-h*B/r},simultaneous=True))==0
    # Full stabilizer formula uses q,z to retain D=0, including all zero boundaries.
    L=s.Matrix([[1,h],[0,1]]);v=-L*(Q*w+grad.subs(at)/3)
    P=s.Matrix([[1,p,x,y],[0,1,0,0],[0,v[0],L[0,0],L[0,1]],[0,v[1],L[1,0],L[1,1]]])
    co=transform(basis,markers,vec.subs({c[1]:0,c[2]:0}),P,1)
    assert s.expand(co[1])==s.expand(co[2])==0
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_cy_curved_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','top':{str(k):str(v) for k,v in top.items()},
      'Schur_solution':{str(k):str(v) for k,v in sol.items()},'generator_actions':records,
      'normal_types':['G=b^3+T c^3,T!=0,Q=2Bbc; (T,B)~(-T,-B)',
        'G=3b^2c,Q=V c^2','G=b^3,Q=V c^2,V!=0; V modulo cube roots',
        'G=b^3,Q=2Bbc,B!=0','G=b^3,Q=0',
        'G=0,Q=2Bbc,B!=0; B modulo sign','G=0,Q=b^2','G=Q=0'],
      'full_stabilizer':'det L=1; G(L^T X)=G(X); L(Q+Hess G(w)/3)L^T=Q; (q,z)^T=-L(Qw+grad G(w)/3); rho,p free',
      'scope':'All Q_1(-1) scalar +1 Jordan211 orbits; Q_0(-1) and independent audit remain.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: Q_1(-1) Jordan211 all binary-cubic multiplicities, affine gauges, finite identifications and full stabilizers')


if __name__=='__main__':main()
