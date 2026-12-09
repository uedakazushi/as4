#!/usr/bin/env python3
"""Zero-curvature Jordan211: all divergence-free derivations; conic and parabola orbits."""
import json
from pathlib import Path
import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur
from verify_quadruple211_cy_outer_orbits import solve_linear_rational
from verify_quadruple22_three_orbits import transform
from verify_unipotent_untwist import flatten

a,b,c=s.symbols('a b c')


def derivation_coordinates(z):
    qa=z[10]*a*a+(z[21]-z[24])*a*b+(z[26]-z[25])*a*c-z[28]*b*b-z[30]*b*c-z[31]*c*c
    qb=z[2]*a*a+(z[17]-z[10])*a*b+z[23]*a*c+z[24]*b*b+(z[25]+z[26])*b*c+z[27]*c*c
    qc=-z[1]*a*a-z[16]*a*b-(z[10]+z[17])*a*c-z[19]*b*b-(z[21]+z[24])*b*c-z[26]*c*c
    return s.Matrix([qa,qb,qc])


def push_derivation(delta,L,w):
    X=s.Matrix([b,c]);newX=L.T*X+a*w;sub={b:newX[0],c:newX[1]}
    newa=s.expand(delta[0].subs(sub,simultaneous=True))
    newbc=L.T.inv()*(delta[1:,:].subs(sub,simultaneous=True)-w*newa)
    return s.Matrix([newa,*newbc]).applyfunc(s.cancel)


def main():
    basis,markers=coordinate_basis((2,1,1),1);z=s.symbols('c0:32');top={z[j]:s.S.Zero for j in [0,3,4,5,6,9,12,13,14,15,18]}
    top.update({z[13]:-1,z[14]:1,z[18]:1});F=flatten(basis,z).subs(top);E,_,minor=schur(F,[1,2,3,6,7,11])
    variables=[x for x in z if x not in top];A,sol=solve_linear_rational(E,variables);assert len(sol)==6 and minor==-1
    F=F.subs(sol,simultaneous=True);vec=(basis*s.Matrix(z)).subs(top).subs(sol,simultaneous=True)
    free=sorted(vec.free_symbols,key=str);assert len(free)==15
    delta=derivation_coordinates(z);assert s.expand(sum(s.diff(delta[j],v) for j,v in enumerate([a,b,c])))==0
    mon=[a*a,a*b,a*c,b*b,b*c,c*c];coeff=s.Matrix([s.Poly(f,a,b,c).coeff_monomial(m) for f in delta for m in mon])
    assert coeff.jacobian(free).rank()==15
    # Exact relations, rather than a dimension-only comparison with an Ore extension.
    cols=list(F.rref()[1]);desc=[4,8,9,12,13,14];R=F[:,cols]*F[desc,cols].inv();expected=s.zeros(16,6)
    for j,(hi,lo) in enumerate(zip(desc,[1,2,6,3,7,11])):expected[hi,j]=1;expected[lo,j]=-1
    for j,poly in [(0,-delta[0]),(2,delta[1]),(4,delta[2])]:
        for k,monomial in zip([0,2,3,10,11,15],mon):expected[k,j]+=s.Poly(poly,a,b,c).coeff_monomial(monomial)
    assert (R-expected).applyfunc(s.expand)==s.zeros(16,6)
    # Full tensor and derivation conjugation agree on affine-group generators; u shifts disappear.
    r,t=s.symbols('r t',nonzero=True);x,y,h,p,q,zz=s.symbols('x y h p q z');w=s.Matrix([x,y])
    for L in [s.diag(r,t),s.Matrix([[1,h],[0,1]]),s.Matrix([[1,0],[h,1]]),s.Matrix([[0,1],[1,0]])]:
        P=s.Matrix([[1,p,x,y],[0,1,0,0],[0,q,L[0,0],L[0,1]],[0,zz,L[1,0],L[1,1]]])
        co=transform(basis,markers,vec,P,L.det());new=derivation_coordinates(co)
        assert (new-push_derivation(delta,L,w)).applyfunc(s.cancel)==s.zeros(3,1)
    # Nondegenerate binary part: q=bc+k a^2 and a cubic Hamiltonian modulo a^3.
    k,D1,D2,U,B,V,C,EE,FF,T=s.symbols('k D1 D2 U B V C E F T')
    H=a*a*(D1*b+D2*c)+a*(U*b*b/2+B*b*c+V*c*c/2)+C*b**3/3+EE*b*b*c+FF*b*c*c+T*c**3/3
    de=s.Matrix([k*a*a+b*c,-k*a*b+s.diff(H,c),-k*a*c-s.diff(H,b)])
    for L in [s.diag(r,1/r),s.Matrix([[0,1],[1,0]])]:
        X=L.T*s.Matrix([b,c]);newH=s.expand(H.subs({b:X[0],c:X[1]},simultaneous=True)/L.det())
        expected=s.Matrix([k*a*a+b*c,-k*a*b+s.diff(newH,c),-k*a*c-s.diff(newH,b)])
        assert (push_derivation(de,L,s.zeros(2,1))-expected).applyfunc(s.cancel)==s.zeros(3,1)
    weights={D1:1,D2:-1,U:2,V:-2,C:3,T:-3,EE:1,FF:-1,B:0}
    newH=H.subs({b:r*b,c:c/r},simultaneous=True)
    assert s.expand(newH-H.subs({v:r**weight*v for v,weight in weights.items()},simultaneous=True))==0
    # Parabola q=ac-b^2: affine unipotent action has the global linear slice E=2V.
    de=s.Matrix([a*c-b*b,D2*a*a+B*a*b+V*a*c+EE*b*b+(2*FF-1)*b*c+T*c*c,
                 -D1*a*a-U*a*b-B*a*c-C*b*b-2*EE*b*c-FF*c*c])
    records={}
    for eps in [1,-1]:
        L=s.Matrix([[eps,2*eps*x],[0,1]]);ww=s.Matrix([x,x*x]);nd=push_derivation(de,L,ww)
        get=lambda f,m:s.Poly(f,a,b,c).coeff_monomial(m)
        action={D1:-get(nd[2],a*a),D2:get(nd[1],a*a),U:-get(nd[2],a*b),B:get(nd[1],a*b),
                V:get(nd[1],a*c),C:-get(nd[2],b*b),EE:get(nd[1],b*b),FF:-get(nd[2],c*c),T:get(nd[1],c*c)}
        assert s.expand(action[EE]-2*action[V]-eps*(EE-2*V+3*x))==0
        assert s.expand((action[EE]-2*action[V]).subs(x,(2*V-EE)/3))==0
        if eps==-1:
            for v in [D1,B,C,FF]:assert s.expand(action[v].subs(x,0)-v)==0
            for v in [D2,U,V,T]:assert s.expand(action[v].subs(x,0)+v)==0
        records[str(eps)]={str(v):str(s.expand(e)) for v,e in action.items()}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_cy_derivation_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','Schur_solution':{str(k):str(v) for k,v in sol.items()},
      'derivation':[str(v) for v in delta],'divergence':'0','parameter_map_rank':15,
      'conic_normal_types':['bc+k a^2','ac-b^2','b^2+k a^2','ab','k a^2'],
      'nondegenerate_weights':{str(k):v for k,v in weights.items()},
      'nondegenerate_involution':'(D1,D2,U,V,C,T,E,F,B) -> (-D2,-D1,-V,-U,-T,-C,-F,-E,-B)',
      'parabola_actions':records,'parabola_normalization':'E=2V; C2 negates D2,U,V,T, fixes D1,B,C,F',
      'scope':'Ore structure for the full Q_0(-1) chart; complete orbits for q=bc+k a^2 and q=ac-b^2 only. Three remaining conic types and independent audit remain.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: zero-curvature Jordan211 all divergence-free Ore derivations; full nondegenerate-conic and parabola orbits')


if __name__=='__main__':main()
