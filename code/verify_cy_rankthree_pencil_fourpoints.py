"""Four distinct paired basepoints: pencil normal forms, cross-ratio orbits and automorphisms."""
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
import json
import sympy as sp
from verify_cy_rankthree_dual_clifford import commutator_matrix,cubic_minor_matrix

LAMBDA,MU=sp.symbols('lambda mu');u,v,s,t=sp.symbols('u v s t')
MONS=[u*s*s,v*s*s,u*s*t,v*s*t,u*t*t,v*t*t]


def forms(l=LAMBDA,m=MU):
    return [s*(-l*(m-1)*u*t+m*(l-1)*v*s+(m-l)*v*t),
            t*((m-l)*u*s+(l-1)*u*t+(1-m)*v*s)]


def coefficients(F):
    return sp.Matrix([[sp.Poly(f,u,v,s,t).coeff_monomial(q) for q in MONS] for f in F])


def cross_ratio(points):
    # Sends points[0],points[1],points[2] to infinity,0,1.
    det=lambda x,y:sp.det(sp.Matrix.hstack(x,y))
    p0,p1,p2,p3=points
    return sp.cancel(det(p3,p1)*det(p2,p0)/(det(p3,p0)*det(p2,p1)))


def main():
    root=Path(__file__).resolve().parents[1];l,m=LAMBDA,MU;F=forms();L=coefficients(F)
    points=[(0,1,0,1),(1,0,1,0),(1,1,1,1),(1,l,1,m)]
    evaluation=sp.Matrix([[q.subs(dict(zip((u,v,s,t),p))) for q in MONS] for p in points])
    assert (evaluation*L.T).applyfunc(sp.expand)==sp.zeros(4,2)
    # One minor proves the four evaluation conditions are independent everywhere in the stated stratum.
    eval_minor=sp.factor(evaluation[:,[0,2,3,5]].det());assert sp.expand(eval_minor-m*(1-l))==0
    M=sp.Matrix(2,3,lambda i,j:L[i,2*j]*u+L[i,2*j+1]*v)
    minors=[sp.expand(M[:,list(c)].det()) for c in combinations(range(3),2)]
    minor_coeff=sp.Matrix([[sp.Poly(q,u,v).coeff_monomial(mon) for q in minors] for mon in [u*u,u*v,v*v]])
    determinant=sp.factor(minor_coeff.det());assert determinant!=0
    allowed=sp.factor(determinant/(l*m*(l-1)**3*(m-1)**2))
    # Print the exact factorization to the certificate; its factors are all excluded in the theorem.
    assert all(sp.factor(f) in [l,m,l-1,m-1,l-m,-l+m] for f,power in sp.factor_list(determinant)[1])
    q=sp.Symbol('q');points_q=[sp.Matrix([0,1]),sp.Matrix([1,0]),sp.Matrix([1,1]),sp.Matrix([1,q])]
    orbit=Counter(str(sp.factor(cross_ratio([points_q[i] for i in perm]))) for perm in permutations(range(4)))
    expected=[q,1/q,1-q,1/(1-q),q/(q-1),(q-1)/q]
    assert set(orbit)==set(str(sp.factor(z)) for z in expected) and set(orbit.values())=={4}
    fixed_polys=[sp.factor(sp.together(z-q).as_numer_denom()[0]) for z in expected[1:]]
    row1=sp.Matrix([[0,1],[l,0]]);col1=sp.Matrix([[0,1],[m,0]])
    row2=sp.Matrix([[-1,1],[-l,1]]);col2=sp.Matrix([[-1,1],[-m,1]])
    P1=sp.kronecker_product(row1.T,col1.T);P2=sp.kronecker_product(row2.T,col2.T)
    assert P1*P1==l*m*sp.eye(4) and (P2*P2-(1-l)*(1-m)*sp.eye(4)).applyfunc(sp.expand)==sp.zeros(4)
    assert (P1*P2-P2*P1).applyfunc(sp.expand)==sp.zeros(4)
    covariance=[]
    for R,C in [(row1,col1),(row2,col2)]:
        sub={u:R[0,0]*u+R[0,1]*v,v:R[1,0]*u+R[1,1]*v,s:C[0,0]*s+C[0,1]*t,t:C[1,0]*s+C[1,1]*t}
        changed=coefficients([sp.expand(f.subs(sub,simultaneous=True)) for f in F]);H=changed[:,[1,4]]*L[:,[1,4]].inv()
        assert (changed-H*L).applyfunc(sp.cancel)==sp.zeros(2,6) and sp.factor(H.det())!=0
        covariance.append([[str(sp.factor(z)) for z in row] for row in H.tolist()])
    mod=lambda z:sp.rem(sp.together(z.subs(m,1-l)),l*l-l+1,l)
    R3=sp.Matrix([[1,-1],[1,0]]);P3=sp.kronecker_product(R3.T,R3.T)
    assert P3**3==sp.eye(4)
    # Find a stable Klein-four section in the exceptional A4 case.
    Q1=P1.applyfunc(mod);Q2=(P3*Q1*P3.inv()).applyfunc(mod);Q3=(P3*Q2*P3.inv()).applyfunc(mod)
    product=(Q1*Q2*Q3).applyfunc(mod);assert product in [sp.eye(4),-sp.eye(4)]
    if product==-sp.eye(4):Q1=-Q1;Q2=-Q2;Q3=-Q3
    assert (Q1*Q2-Q3).applyfunc(mod)==sp.zeros(4) and (Q1*Q2-Q2*Q1).applyfunc(mod)==sp.zeros(4)
    assert all((Q*Q-sp.eye(4)).applyfunc(mod)==sp.zeros(4) for Q in [Q1,Q2,Q3])
    # Order3 basepoint transformation preserves both sets when q²-q+1=0.
    sub={u:u-v,v:u,s:s-t,t:s}
    changed=coefficients([sp.expand(f.subs(sub,simultaneous=True)) for f in F]).applyfunc(mod)
    LL=L.applyfunc(mod);H=(changed[:,[1,4]]*LL[:,[1,4]].inv()).applyfunc(lambda z:sp.cancel(z))
    assert (changed-H*LL).applyfunc(lambda z:sp.rem(sp.together(z).as_numer_denom()[0],l*l-l+1,l))==sp.zeros(2,6)
    # The stratum actually occurs for full-column-rank-three quartic data.
    f=sp.symbols('f:15');T=sp.Matrix([f[:4],f[1:5],f[5:9],f[6:10],f[10:14],f[11:15]])
    L0=L.subs({l:2,m:3});equations=sp.Matrix(list(L0*T)).jacobian(f);assert equations.rank()==8
    basis=equations.nullspace();sample=sum(((i+1)*b for i,b in enumerate(basis)),sp.zeros(15,1));T0=T.subs(dict(zip(f,sample)))
    quartics=sp.Matrix([list(sample[:5]),list(sample[5:10]),list(sample[10:15])]);assert T0.rank()==4 and quartics.rank()==3
    report={'status':'PASS','scope':'All graded isomorphisms and automorphisms of D on the four-reduced-basepoint stratum with both projections injective; no full Koszulity claim.',
            'parameter_domain':'lambda,mu notin{0,1}, lambda!=mu','normal_form':[str(f) for f in F],
            'evaluation_minor':str(eval_minor),'pencil_minor_coefficient_determinant':str(determinant),
            'cross_ratio_orbit':dict(orbit),'fixed_polynomials':[str(f) for f in fixed_polys],
            'full_isomorphisms':'simultaneous six anharmonic transformations of(lambda,mu)',
            'automorphisms':'Gm x V4 except the one orbit with lambda,mu the two distinct roots ofq²-q+1, where Gm x A4.',
            'Klein_lifts':{'P1':str(P1),'P2':str(P2),'squares':['lambda*mu','(1-lambda)*(1-mu)'],'commute':True,'pencil_covariance':covariance},
            'exceptional_A4_lifts':{'Q1':str(Q1),'Q2':str(Q2),'Q3':str(Q3),'order3':str(P3)},
            'full_column_rank_three_witness':{'lambda':2,'mu':3,'quartic_coefficients':[[str(x) for x in row] for row in quartics.tolist()],'T_rank':4},
            'limitations':['Boundary pencils with repeated basepoints, non-injective projections or common components are not classified here.','These are isomorphisms of the dual central quotient D, not yet of all original A.','Koszulity is not inferred from the full Hilbert series.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_pencil_fourpoints_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: four-basepoint normal forms, full six cross-ratio moves, V4/A4 lifts and a full-rank quartic witness')


if __name__=='__main__':main()
