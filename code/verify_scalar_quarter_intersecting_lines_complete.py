"""Complete scalar +/-i c=2 intersecting-lines projection P1, all coefficient boundaries."""
from pathlib import Path
from itertools import combinations,product
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf,pbw
from verify_x_full22 import exact_hilbert_from_coefficients
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_intersecting_lines_complete'

def main():
 r=next(r for r in json.loads((ROOT/'certificates/scalar_quarter_line_one_projection_reduction_certificate.json').read_text())['all32_normalized_support_kernels']if r['case']=='product_align'and r['support']==[0,0,0]);B0=s.Matrix(r['B']);tt=s.symbols('t:7');t0,t1,t2,t3,t4,t5,t6=tt;Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();cb=s.Matrix(list(B0)).jacobian(tt);ix=cb.T.rref()[1];BI=cb[list(ix),:].inv();A,B,C,D,u,v=s.symbols('A B C D u v');G=s.Matrix([[A,0,0,0],[0,B,0,u],[0,0,C,v],[0,0,0,D]])
 P=s.kronecker_product(G,G)*Z;T=ZI*P[list(rows),:];assert P==Z*T;BN=(T*B0*T.T).applyfunc(s.expand);new=(BI*s.Matrix(list(BN))[list(ix),:]).applyfunc(s.factor)
 expected=[A*A*(B*C*t0+B*t1*v-C*t3*u),A*A*B*D*t1,A*B*C*(B*t2-(t5+t6)*u),A*A*C*D*t3,A*B*C*(C*t4+(t5+t6)*v),A*B*C*D*t5,A*B*C*D*t6]
 assert (new-s.Matrix(expected)).applyfunc(s.expand)==s.zeros(7,1);assert (BN-B0.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
 GS=s.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]]);PS=s.kronecker_product(GS,GS)*Z;TS=ZI*PS[list(rows),:];assert PS==Z*TS;BS=(TS*B0*TS.T).applyfunc(s.expand);swap=(BI*s.Matrix(list(BS))[list(ix),:]).applyfunc(s.factor);assert list(swap)==[-t0,t3,-t4,t1,-t2,t5+2*t6,-t6]
 assert B0[3,:].subs({t2:0,t4:0,t6:-t5})==s.zeros(1,10)
 charts=[]
 expected_gb={'radical_nonzero':[t0*t1,t0*t3,t0*t5*t5-2*t0*t5+2*t0,t1*t3,t1*t5-2*t1,t3*t5], 'both':[t0*t5*t5,t1*t1-t3*t3,t1*t5+t3*t5,t3*t5*t5], 'one':[t0*t5*t5,t1*t5*t5,t3*t3,t3*t5]}
 for name,sub in [('radical_nonzero',{t2:0,t4:0,t6:1-t5}),('both',{t2:-1,t4:1,t6:-t5}),('one',{t2:-1,t4:0,t6:-t5})]:
  BB=B0.subs(sub);pp8=[pf(BB.extract(I,I))for I in combinations(range(10),8)];gb=s.groebner([p for p in pp8 if p],t0,t1,t3,t5,extension=s.I);assert list(gb)==expected_gb[name];charts.append({'case':name,'substitution':str(sub),'pf8_groebner':list(map(str,gb))})
 # All dimension-loss branches, universally in every remaining amplitude.
 for sub in [{t0:0,t2:0,t3:0,t4:0,t5:2,t6:-1},{t0:0,t1:0,t2:0,t4:0,t5:0,t6:1},{t1:0,t2:-1,t3:0,t4:1,t5:0,t6:0},{t2:-1,t3:0,t4:0,t5:0,t6:0}]:
  BB=B0.subs(sub);assert all(s.expand(BB.extract(range(4),I).det())==0 for I in combinations(range(10),4))
 # Every parameter point on the remaining quantum line has rank6; actual U4 iff eta!=0,2.
 e=s.symbols('e');Dsub=dict(zip(tt,[0,0,0,0,0,e,1-e]));BD=B0.subs(Dsub)
 p6=[s.factor(pf(BD.extract(I,I)))for I in combinations(range(10),6)];g6=s.factor(s.gcd_list([p for p in p6 if p]));assert g6!=0 and not g6.free_symbols
 m4=[s.factor(BD.extract(range(4),I).det())for I in combinations(range(10),4)];g4=s.factor(s.gcd_list([p for p in m4 if p]));g4poly=s.Poly(g4,e,extension=s.I);assert set(s.roots(g4poly))=={s.S.Zero,s.Integer(2)}
 # The six exact exclusion representatives cover exceptional amplitudes and all nilpotent h=0 boundaries.
 exclusions=[('both_plus',[0,1,-1,1,1,0,0],22),('both_minus',[0,1,-1,-1,1,0,0],21)]+[(name,[amp,0,0,0,0,ee,1-ee],22)for name,amp in [('exceptional',1),('quantum_boundary',0)]for ee in [1+s.I,1-s.I]];er=[]
 for name,params,dim in exclusions:
  F=(Z*B0.subs(dict(zip(tt,params)))*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());assert R.cols==6
  rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,3);assert dims==[1,4,10,dim];er.append({'case':name,'parameters':list(map(str,params)),'hilbert':dims,'exact_quotient':cert})
 def relation(items):
  out=s.zeros(16,1)
  for i,j,val in items:out[4*i+j]+=val
  return out
 q=s.symbols('q',nonzero=True);eta=(1+s.I)*(q-1)/(q-s.I);q_e=s.I*(e-1+s.I)/(e-1-s.I)
 assert s.cancel(q_e.subs(e,eta)-q)==0 and s.cancel(eta.subs(q,-1/q)-(2-eta))==0
 RQ=s.Matrix.hstack(*[relation([(i,j,1),(j,i,-val)])for i,j,val in [(0,1,q),(0,2,-1/q),(0,3,s.I),(1,2,-s.I*q),(1,3,1),(2,3,1)]])
 FQ=(Z*BD.subs(e,eta)*Z.T).applyfunc(s.cancel);rr=RQ.T.rref()[1];assert (FQ-RQ*RQ[list(rr),:].inv()*FQ[list(rr),:]).applyfunc(s.cancel)==s.zeros(16)
 assert s.cancel((q-1/q).subs(q,-1/q)-(q-1/q))==0
 survivors=[]
 for epsilon in [0,1]:
  params=[0,0,-1,0,epsilon,1,-1];BB=B0.subs(dict(zip(tt,params)));FF=(Z*BB*Z.T).applyfunc(s.expand)
  RT=s.Matrix.hstack(relation([(1,0,1),(0,1,s.I)]),relation([(2,0,1),(0,2,s.I)]),relation([(2,1,1),(1,2,-1)]),relation([(3,0,1),(0,3,s.I),(0,1,-2),(0,2,2*epsilon)]),relation([(3,1,1),(1,3,-1),(1,2,-2*epsilon*s.I)]),relation([(3,2,1),(2,3,-1),(1,2,2*s.I)]))
  ir=RT.T.rref()[1];assert (FF-RT*RT[list(ir),:].inv()*FF[list(ir),:]).applyfunc(s.expand)==s.zeros(16)
  assert BB.rank()==6 and BB[:4,:].rank()==4 and s.Matrix(4,64,list(FF)).rank()==4
  assert cyclic(s.Matrix(list(FF)),s.I).applyfunc(s.expand)==s.zeros(256,1)
  survivors.append({'epsilon':epsilon,'parameters':params,'PBW':pbw(RT),'relations':[[str(v)for v in row]for row in RT.T.tolist()]})
  group_sub={D:B}
  if epsilon:group_sub[C]=B
  param_action=new.subs(dict(zip(tt,params))).subs(group_sub,simultaneous=True);scale=A*B*B*(B if epsilon else C)
  assert (param_action-scale*s.Matrix(params)).applyfunc(s.expand)==s.zeros(7,1)
 # The extra T1 involution is b<->c,d->-d. It is absent for T0 by support of r.
 p1=[0,0,-1,0,1,1,-1];co=swap.subs(dict(zip(tt,p1)));extra=new.subs(dict(zip(tt,list(co))),simultaneous=True).subs({A:1,B:1,C:1,D:-1,u:0,v:0});assert list(extra)==p1
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete scalar +/-i c2 projection U=(ab,ac,ad,bc), all coefficient and rank boundaries, regularity, isomorphism and automorphisms.',
 'full_group_action':list(map(str,new)),'swap_action':list(map(str,swap)),'all_three_vector_charts':charts,'quantum_line_rank':{'all_pf6_gcd':str(g6),'all_symmetric4minors_gcd':str(g4),'eta_in_q':str(eta)},'all_six_exclusions':er,'two_PBW_survivors':survivors,
 'quantum_classes':'q nonzero excluding1,-1,i; q identified with-1/q; invariant q-1/q excludes0,2i. Negative sign by conjugation.',
 'automorphisms':{'Q':'diagonal torus4, with b/c swap exactly at q=-i (positive sign).','T0':'a->A*a,b->B*b,c->C*c,d->B*d+u*b+v*c; A*B*C nonzero.','T1':'a->A*a,b->B*b,c->B*c,d->B*d+u*b+v*c; A*B nonzero; additionally b/c swap and d->-d.'},
 'limitations':['Only this projection is classified here; integration of all c2 projection cases is separate.','c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full group and three exhaustive coefficient charts, every rank/symmetric boundary and exclusion, quantum recognition/isomorphisms, two PBW survivors and full automorphisms')
if __name__=='__main__':main()
