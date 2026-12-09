"""Complete edge support by a universal free-two-generator quotient obstruction."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import json
import sympy as s
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_edge_complete'

def main():
 previous=json.loads((ROOT/'certificates/scalar_quarter_edge_nonzero_line_chart_complete_certificate.json').read_text());assert previous['status']=='PASS'
 source=json.loads((ROOT/'certificates/scalar_quarter_edge_matrix_component_complete_certificate.json').read_text());assert source['status']=='PASS';u=s.symbols('u:12');C=s.Matrix(source['C']);selected=list(combinations(range(5),2))+[(0,9),(1,8)];assert [C[j,k]for j,k in selected]==list(u)
 D=s.diag(*([1]*5+[s.I]*6));B=D*C*D;a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 def primitive(p):return rr.from_expr(s.Poly(p.as_expr(),*u,domain=s.QQ).primitive()[1].as_expr())
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==157;pp=[primitive(pf(ix))for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];raw=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero)for k in range(6)];H=[primitive(q)for q in raw]
 assert [str(q.as_expr())for q in H]==previous['primitive_cubics']
 proof=json.loads((ROOT/'research_inputs/scalar_quarter_edge_complete_witness.json').read_text());assert proof['variables']==list(map(str,u))and proof['pf_indices']==[list(ix)for ix in indices];assert proof['powers']==[2,2];F=[u[2]-2*u[11],u[4]-2*u[10]];assert all(s.expand(f-s.sympify(q))==0 for f,q in zip(F,proof['generators']));W=proof['witness'];assert len(W)==158 and all(len(row)==2 for row in W)
 for k,f in enumerate(F):assert sum((p*rr.from_expr(s.sympify(row[k]))for p,row in zip(pp+[H[0]],W)),rr.zero)==rr.from_expr(f)*H[1]**2
 print('TWO_UNIVERSAL_CROSS_CHART_IDENTITIES_PASS',flush=True)
 x,y,z,w=s.symbols('x y z w');G=s.Matrix([[x,y],[z,w]]);PS=s.zeros(5);PK=s.zeros(6)
 for inds in [[0,2],[1,3]]:
  for j in range(2):
   for k in range(2):PS[inds[j],inds[k]]=G[j,k]
 PS[4,4]=1;PK[0,0]=G.det();PK[5,5]=1
 for inds in [[1,3],[2,4]]:
  for j in range(2):
   for k in range(2):PK[inds[j],inds[k]]=G[j,k]
 T=s.diag(PS,PK);Cp=(T*C*T.T).applyfunc(s.expand);us=[Cp[j,k]for j,k in selected];su=dict(zip(u,us));assert(C.subs(su,simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11)
 hp=s.Matrix([s.expand(q.as_expr().subs(su,simultaneous=True))for q in raw]);hh=s.Matrix([q.as_expr()for q in raw]);assert(hp-PS.det()*PK*hh).applyfunc(s.expand)==s.zeros(6,1)
 assert all(s.expand(f.subs(su,simultaneous=True)-G.det()*f)==0 for f in F)
 # A c,d interchange transports either nonzero cross column to the c column.
 PS2=s.zeros(5);PS2[1,0]=PS2[0,1]=PS2[3,2]=PS2[2,3]=PS2[4,4]=1;PK2=s.zeros(6);PK2[0,0]=1;PK2[2,1]=PK2[1,2]=PK2[4,3]=PK2[3,4]=1;PK2[5,5]=-1;T2=s.diag(PS2,PK2);Cp=T2*C*T2.T;su2={uu:Cp[j,k]for uu,(j,k)in zip(u,selected)};assert(C.subs(su2,simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11)
 hp=s.Matrix([s.expand(q.as_expr().subs(su2,simultaneous=True))for q in raw]);assert(hp-PS2.det()*PK2*hh).applyfunc(s.expand)==s.zeros(6,1)
 assert s.expand(F[0].subs(su2,simultaneous=True)-F[1])==0 and s.expand(F[1].subs(su2,simultaneous=True)-F[0])==0
 print('ALL_NONZERO_CROSS_COMPONENTS_COVERED_PASS',flush=True)
 # All symmetric columns and every commutator except ab die on the quotient
 # V -> span(a,b). The last two ab-row entries vanish by the two identities.
 kab=[(j,s.expand(C[5,j]))for j in range(11)if C[5,j]];assert kab==[(4,-u[10]-u[11]+u[2]/2+u[4]/2),(10,-u[10]/2+u[11]/2-u[2]/4+u[4]/4)]
 lin={u[2]:2*u[11],u[4]:2*u[10]};assert C[5,:].subs(lin)==s.zeros(1,11);pi=s.Matrix([[1,0,0,0],[0,1,0,0]]);quotient_relations=(s.kronecker_product(pi,pi)*Z*B.subs(lin)).applyfunc(s.expand);assert quotient_relations==s.zeros(4,11)
 assert 2**7==128 and s.binomial(10,3)==120 and 2**7>s.binomial(10,3)
 print('FREE_TWO_GENERATOR_QUOTIENT_AND_DEGREE7_OBSTRUCTION_PASS',flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete scalar Nakayama +/-i edge support, all twelve coefficients: exactly the matrix family plus the swap-Ore class.','pf_indices':indices,'cross_chart_identities':[str(f)+' times H_ac^2 belongs to (Pf8,H_ab)'for f in F],'unprimitive_cubics':list(map(lambda q:str(q.as_expr()),raw)),'cross_component_action':'raw H transforms by det(PS)*PK; GL2 on a,b and c/d interchange cover every nonzero cross component','ab_commutator_row':[(j,str(v))for j,v in kab],'vanishing_quotient_relation_matrix':quotient_relations.tolist(),'excluded_quotient':'A/(c,d) is k<a,b>; degree7 dimension128 exceeds target120','regular_families':['A_M with detM,det(I-M),det(M-iI),detM+i nonzero; ordinary isomorphism iff Mprime conjugate to M or i M^-1','One additional swap-Ore algebra S, Aut_gr=GL2 x Gm x C2; distinct from every A_M'],'dependencies':['scalar_quarter_edge_matrix_component_complete','scalar_quarter_edge_nonzero_line_chart_complete'],'limitations':['General six-edge coefficients and base configurations without four independent points remain open; c0 and other global strata remain open.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete edge-support classification including the full zero-line boundary')
if __name__=='__main__':main()
