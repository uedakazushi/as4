"""Universal degenerate-tangent chart: a second quadric is forced.
All branch divisions and the cyclic-pencil argument are in the accompanying proof.
"""
from pathlib import Path
from itertools import combinations
import sympy as s,json
ROOT=Path(__file__).resolve().parents[1]
SLUG='cy_zero_commutators_degenerate_chart_second_quadric'

def coefficients(poly,variables):return list(s.Poly(s.expand(poly),*variables).coeffs())
def matrix_span_equal(a,b,unknowns):
    A,_=s.linear_eq_to_matrix(a,unknowns);B,_=s.linear_eq_to_matrix(b,unknowns)
    assert A.rank()==B.rank()==A.col_join(B).rank()
    return A.rank()
def minors(u,v):return s.Matrix([s.expand(u[i]*v[j]-u[j]*v[i]) for i,j in combinations(range(4),2)])
def wedge(u,v):return s.expand(u[0]*v[5]-u[1]*v[4]+u[2]*v[3]+u[3]*v[2]-u[4]*v[1]+u[5]*v[0])
def main():
    b,c,d,a=s.symbols('b c d a');lc=s.symbols('l0:3');mc=s.symbols('m0:3');nc=s.symbols('n0:3');fc=s.symbols('f0:6')
    l=sum(v*x for v,x in zip(lc,[b,c,d]));m=sum(v*x for v,x in zip(mc,[b,c,d]));n=sum(v*x for v,x in zip(nc,[b,c,d]))
    mon2=[b*b,b*c,b*d,c*c,c*d,d*d];f3=sum(v*x for v,x in zip(fc,mon2))
    f1=b*l+d*m;f2=-c*l+d*n;f4=-c*m-b*n
    assert s.expand(c*f1+b*f2+d*f4)==0
    # Full quadratic syzygy space: 18 unknown coefficients, rank10, nullity8.
    vv=s.symbols('v:18');triple=[sum(vv[6*j+i]*mon2[i] for i in range(6)) for j in range(3)]
    S,_=s.linear_eq_to_matrix(coefficients(c*triple[0]+b*triple[1]+d*triple[2],[b,c,d]),vv);assert S.rank()==10
    K,_=s.linear_eq_to_matrix([s.Poly(f,b,c,d).coeff_monomial(mm) for f in [f1,f2,f4] for mm in mon2],lc+mc+nc);assert K.rank()==8
    A=s.expand(d*d*n-c*d*l-c*f3).subs(b,0);B=s.expand(b*d*l-b*f3+d*d*m).subs(c,0)
    assert s.expand((f1*f2+f3*f4).subs(b,0)-m.subs(b,0)*A)==0
    assert s.expand((f1*f2+f3*f4).subs(c,0)-n.subs(c,0)*B)==0
    desired=[mc[2],nc[2],fc[0],fc[3],fc[2]-lc[0],fc[4]+lc[1],fc[5]-lc[2]-mc[0],nc[1]-mc[0]-2*lc[2]]
    branch_rank=matrix_span_equal(coefficients(A,[c,d])+coefficients(B,[b,d]),desired,lc+mc+nc+fc);assert branch_rank==8
    # Both non-divisible factors: full normalization and two independent quadrics.
    al,be,mu,nu,xi,ka,X=s.symbols('al be mu nu xi ka X');ll=al*b+be*c;mm=mu*b+nu*c;nn=xi*b+mu*c
    ff1=b*ll+d*mm;ff2=-c*ll+d*nn;ff4=-c*mm-b*nn;ff3=al*b*d-be*c*d+mu*d*d+ka*b*c
    hh=s.cancel((ff1*ff2+ff3*ff4)/(b*c));assert s.denom(hh)==1
    q=[a*a+hh,a*b+ff1,a*c+ff2,a*d+ff3,ff4,b*c];q=[s.expand(z.subs(a,X-mu*d-al*b+be*c)) for z in q]
    qn=[q[0]+2*al*q[1]-2*be*q[2]+2*mu*q[3]-ka*q[4]-2*(2*al*be+ka*mu)*q[5],q[1]-2*be*q[5],q[2]+2*al*q[5],q[3]-ka*q[5],q[4]+2*mu*q[5],q[5]]
    expected=[X*X+nu*xi*d*d,X*b+nu*c*d,X*c+xi*b*d,X*d,-xi*b*b-nu*c*c,b*c]
    assert all(s.expand(v-w)==0 for v,w in zip(qn,expected))
    z=s.symbols('z:6');change=s.Matrix([z[0]+2*al*z[1]-2*be*z[2]+2*mu*z[3]-ka*z[4]-2*(2*al*be+ka*mu)*z[5],z[1]-2*be*z[5],z[2]+2*al*z[5],z[3]-ka*z[5],z[4]+2*mu*z[5],z[5]]).jacobian(z);assert change.det()==1
    Q0=z[0]*z[5]-z[1]*z[2]-z[3]*z[4];Q1=z[0]*z[4]+xi*z[1]**2+nu*z[2]**2-4*nu*xi*z[3]*z[5]
    assert all(s.expand(f.subs(dict(zip(z,expected)),simultaneous=True))==0 for f in [Q0,Q1])
    assert s.Poly(Q0,*z).coeff_monomial(z[0]*z[4])==0 and s.Poly(Q1,*z).coeff_monomial(z[0]*z[4])==1
    # Asymmetric branch, after gauge m=0; t is completely arbitrary.
    tb,tc,td,A0,alpha,beta=s.symbols('tb tc td A alpha beta');t=tb*b+tc*c+td*d
    q=[A0*(A0-2*l)-n*t,b*A0,c*(A0-2*l)+d*n,d*A0+c*t,-b*n,b*c]
    u=s.Matrix([A0,n,-c,0]);v=s.Matrix([t,A0-2*l,d,b]);pl=minors(u,v)
    assert (pl-s.Matrix([q[0],q[3],q[1],q[2],-q[4],-q[5]])).applyfunc(s.expand)==s.zeros(6,1)
    pencil=(alpha*u+beta*v).jacobian([A0,b,c,d]);det=s.factor(pencil.det())
    expected_det=beta*(nc[2]*alpha**3+(nc[1]-2*lc[2])*alpha**2*beta-(2*lc[1]+td)*alpha*beta**2-tc*beta**3)
    assert s.expand(det-expected_det)==0
    # Identically singular pencil: no extra denominator other than n_b !=0.
    spec={nc[2]:0,nc[1]:2*lc[2],td:-2*lc[1],tc:0}
    qs=[s.expand(f.subs(spec,simultaneous=True).subs(A0,X+2*lc[1]*c)) for f in q]
    b2=-(qs[4]+2*lc[2]*qs[5])/nc[0]
    out=[b2,qs[1]-2*lc[1]*qs[5],qs[5],qs[3]-tb*qs[5],qs[2]+2*lc[0]*qs[5],qs[0]+2*lc[0]*qs[1]+2*lc[2]*qs[3]-2*lc[1]*qs[2]+nc[0]*tb*b2-4*lc[0]*lc[1]*qs[5]]
    goal=[b*b,b*X,b*c,X*d,c*X+nc[0]*b*d,X*X];assert all(s.cancel(f-g)==0 for f,g in zip(out,goal))
    bz=-(z[4]+2*lc[2]*z[5])/nc[0]
    oz=s.Matrix([bz,z[1]-2*lc[1]*z[5],z[5],z[3]-tb*z[5],z[2]+2*lc[0]*z[5],z[0]+2*lc[0]*z[1]+2*lc[2]*z[3]-2*lc[1]*z[2]+nc[0]*tb*bz-4*lc[0]*lc[1]*z[5]])
    change_det=s.factor(oz.jacobian(z).det());assert s.cancel(change_det**2-1/nc[0]**2)==0
    rank_three=s.hessian(z[0]*z[5]-z[1]**2,z);assert rank_three.rank()==3
    # General cyclic-pencil quadric identity, then a universal cyclic-basis witness.
    T=s.Matrix(4,4,s.symbols('t:16'));xx=s.Matrix(s.symbols('x:4'));pairs=list(combinations(range(4),2))
    ext=s.Matrix([[T.extract(ij,kl).det() for kl in pairs] for ij in pairs])
    zz=minors(xx,T*xx)
    assert (ext*zz-minors(T*xx,T*T*xx)).applyfunc(s.expand)==s.zeros(6,1)
    assert wedge(zz,ext*zz)==0
    cc=s.symbols('c:4');comp=s.Matrix([[0,0,0,-cc[0]],[1,0,0,-cc[1]],[0,1,0,-cc[2]],[0,0,1,-cc[3]]]);e0=s.eye(4)[:,0];e2=s.eye(4)[:,2]
    witness=minors(e0,e2);assert wedge(witness,witness)==0 and wedge(witness,minors(comp*e0,comp*e2))==-1
    report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Six independent quadrics with a rank-six relation and a rank-three differential point having degenerate tangent restriction force a second independent quadric.',
      'syzygy_map_rank':10,'syzygy_parameter_rank':8,'both_nondivisible_linear_conditions_rank':branch_rank,
      'both_nondivisible_normal_forms':[str(q) for q in expected],'independent_relations':[str(Q0),str(Q1)],
      'asymmetric_pencil_determinant':str(det),'singular_pencil_change_determinant':str(change_det),'singular_pencil_rank_three_relation':'z0*z5-z1**2',
      'cyclic_pencil_universal_identity':True,'cyclic_basis_witness':-1,
      'limitations':['Tangent normalization, exhaustive integral-domain branch argument and cyclicity from independent minors are proved in the manuscript, not inferred from numerical samples.','Independent audit and global AS4 classification remain open.']}
    (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full syzygy, exhaustive branch identities, singular pencil, universal cyclic second quadric')
if __name__=='__main__':main()
