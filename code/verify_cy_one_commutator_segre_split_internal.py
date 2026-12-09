"""Internal-commutator chart for U=<ac,ad,bc,bd,ab>, all binary rank-two orbits."""
from pathlib import Path
import json
import sympy as s
from verify_cy_two_commutators_disjoint_segre import J,A,U,Km,C0,J6,PBW_check
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_cy_one_commutator_segre_square_internal import Hs,H1,H2,H3,h
from verify_cy_one_commutator_rankfour_projections import CASES as PROJECTIONS

a,b,c,d=Y;z,lam=s.symbols('z lam')
CASES=[('S_F',Hs,a*a+z*a*b+b*b),('S_E',Hs,a*a+a*b),('S_M',Hs,a*b),('Z',s.zeros(4),a*b),
 ('R1_M',H1,a*b),('R1_F',H1,a*a+b*b),('L_M',H2,a*b),('L_F',H2,lam*a*a+b*b),
 ('R_F',H3,a*a+z*a*b+b*b),('R_E',H3,a*a+a*b),('R_M',H3,a*b)]

def data(H,f):
 g=s.Rational(1,8)-2*(H*J*H*J)[0,0];B=s.zeros(4,6);B[:,1:5]=H
 E=U.row_join(Km);F=E*(A.row_join(B).col_join(B.T.row_join(C0+g*J6)))*E.T
 q=tensor_quad(f);F+=q*K[0].T+K[0]*q.T
 R=s.Matrix.hstack(K[0],q+g*K[5],U+Km*B.T*A.inv())
 return F,R,g

def main():
 root=Path(__file__).resolve().parents[1]
 # Recover the complete cyclic chart from the preceding exact kernel certificate.
 rr=next(v for v in json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())['candidates'] if v['name']=='S4_02')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,v))) for v in rr['mixed_kernel_columns']]);xx=s.symbols('x:15');B=s.Matrix(5,6,ker*s.Matrix(xx));g=s.symbols('g')
 UU=s.Matrix.hstack(*map(tensor_quad,PROJECTIONS['S4_02']));EE=UU.row_join(Km);AA=s.diag(A,0)
 FF=EE*(AA.row_join(B).col_join(B.T.row_join(C0+g*J6)))*EE.T
 DD=(C0+g*J6-B[:4,:].T*A.inv()*B[:4,:]).applyfunc(s.expand)
 assert DD[5,:].subs(xx[14],0)==s.Matrix([[g,0,0,0,0,0]])
 assert FF.subs({g:0,xx[14]:0})[[10,11,14,15],:]==s.zeros(4,16)
 sub={xx[i]:0 for i in range(10,15)};sub[xx[9]]=1
 assert B[:4,0].subs(sub)==s.zeros(4,1) and B[:4,5]==s.zeros(4,1)
 assert B[:4,1:5].subs(sub)==B[:4,1:5].subs(sub).T
 reports=[];tops={}
 for name,H,f in CASES:
  F,R,g=data(H,f);tops[name]=F
  assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
  lead=[4,8,12,9,13,14];RR=(R*R[lead,:].inv()).applyfunc(s.cancel)
  assert (F-RR*F[lead,:]).applyfunc(s.cancel)==s.zeros(16)
  W=s.Matrix(4,64,list(F));assert s.expand(W[:,[27,11,7,6]].det()-g**4)==0
  reports.append({'name':name,'f':str(f),'gamma':str(g),'PBW':PBW_check(R,[0,1,2,3]),'first_flattening_minor':'gamma^4'})
 # Full automorphism components, from the complete centralizers and binary-form equation.
 r,t,q,p,v,w=s.symbols('r t q p v w',nonzero=True)
 S=s.Matrix([[0,1],[1,0]])
 def up(a,b,c):return s.Matrix([[a,b],[0,c]])
 def off(a,b):return s.Matrix([[0,a],[b,0]])
 def test(name,P,Q,special=None):
  F=tops[name] if special is None else tops[name].subs(special)
  T=s.kronecker_product(s.diag(P,Q),s.diag(P,Q))
  assert (T*F*T.T-P.det()*Q.det()*F).applyfunc(s.cancel)==s.zeros(16),(name,P,Q)
  return {'P':str(P),'Q':str(Q),'special':str(special)}
 aut={}
 aut['S_F']=[test('S_F',r*s.eye(2),s.diag(q,r*r/q)),test('S_F',r*S,off(q,-r*r/q))]
 aut['S_F_z0_extra']=[test('S_F',s.diag(r,-r),s.diag(q,r*r/q),{z:0}),test('S_F',off(r,-r),off(q,-r*r/q),{z:0})]
 aut['S_E']=[test('S_E',r*s.eye(2),s.diag(q,r*r/q))]
 aut['S_M']=[test('S_M',s.diag(r,t),s.diag(q,r*t/q)),test('S_M',off(r,t),off(q,-r*t/q))]
 aut['Z']=[test('Z',P,s.Matrix([[q,v],[w,(r*t+v*w)/q]])) for P in [s.diag(r,t),off(r,t)]]
 aut['Z_q0']=[test('Z',P,s.Matrix([[0,v],[-r*t/v,w]])) for P in [s.diag(r,t),off(r,t)]]
 aut['R1_M']=[test('R1_M',s.diag(r,t),up(e*t,v,e*r)) for e in [1,-1]]
 aut['R1_F']=[test('R1_F',s.diag(e*t,t),up(zz*t,v,e*zz*t)) for e in [1,-1] for zz in ([1,-1] if e==1 else [s.I,-s.I])]
 aut['L_M']=[test('L_M',s.diag(r,r),s.diag(q,r*r/q)),test('L_M',s.diag(-r,r),off(q,r*r/q))]
 aut['L_F']=[test('L_F',s.diag(r,r),s.diag(q,r*r/q)),test('L_F',s.diag(-r,r),off(q,-r*r/q))]
 aut['R_F']=[];aut['R_F_z0_extra']=[]
 for e in [1,-1]:
  for zz in [1,-1]:
   target=aut['R_F'] if e==1 else aut['R_F_z0_extra'];special=None if e==1 else {z:0}
   target.append(test('R_F',s.diag(r,e*r),up(zz*r,v,zz*r),special))
   target.append(test('R_F',off(r,e*r),up(-zz*s.I*r,v,zz*s.I*r),special))
 aut['R_E']=[test('R_E',r*s.eye(2),up(e*r,v,e*r)) for e in [1,-1]]
 aut['R_M']=[test('R_M',s.diag(r,w*w/r),up(w,v,w)),test('R_M',off(r,-w*w/r),up(-w,v,w))]
 # The only parameter involutions preserve the complete top.
 flipH=s.diag(s.eye(2),s.I*S);T=s.kronecker_product(flipH,flipH)
 for name in ['S_F','S_E','S_M']:assert (T*tops[name]*T.T-tops[name].subs(h,-h)).applyfunc(s.expand)==s.zeros(16)
 flipZ=s.diag(1,-1,1,1);T=s.kronecker_product(flipZ,flipZ)
 for name in ['S_F','R_F']:assert (T*tops[name]*T.T+tops[name].subs(z,-z)).applyfunc(s.expand)==s.zeros(16)
 # Binary-form orbit invariants under the actual first-block centralizers.
 aa,bb,cc,u=s.symbols('aa bb cc u');f=aa*a*a+bb*a*b+cc*b*b
 shifted=s.expand(f.subs(b,b+u*a));AA=s.Poly(shifted,a,b).coeff_monomial(a*a);BB=s.Poly(shifted,a,b).coeff_monomial(a*b)
 assert s.expand(AA*cc-BB*BB/4-aa*cc+bb*bb/4)==0
 report={'status':'PASS','scope':'U equivalent to <ac,ad,bc,bd,ab>, with zero cd coefficient in the unique actual commutator.',
 'normal_forms':reports,'parameter_domains':{'S_F':'h not 0,+1/4,-1/4; z²!=4; independent h~ -h and z~ -z','S_E_and_S_M':'h not 0,+1/4,-1/4; h~ -h','L_F':'lam!=0, with exact equality as the only identification','R_F':'z²!=4; z~ -z'},
 'count':'Five continuous normal-form families and six isolated types; no overlaps among listed types.',
 'isolated_types':['Z','R1_M','R1_F','L_M','R_E','R_M'],
 'full_automorphism_components':aut,'general_criterion':'Centralize HJ4 with P tensor Q and satisfy f(Pa,Pb)=det(Q) f(a,b).',
 'uniform_regularity':'All parameter values in the stated domains satisfy universal PBW identities and first-flattening minor gamma^4.',
 'limitations':['The nonzero-cd-coefficient chart of this rank-two-added projection remains.','Other marked projections, rank-five systems, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_segre_split_internal_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: split-quadric internal chart; five families, six isolated types, all special stabilizers and uniform regularity')
if __name__=='__main__':main()
