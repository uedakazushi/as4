"""Exclude c1 line-supported projections containing all binary quadrics of the line ideal."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_full_binary_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;ij=list(combinations(range(11),2));u=s.symbols('u:12');Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]]);report_cases=[]
expected=[('right_ruling',[a*a,a*b,b*b,a*c,b*c],1),('secant',[a*a,a*b,b*b,a*c,b*d],110),('tangent',[a*a,a*b,b*b,a*c,a*d+b*c],112)]
for rec,(name,U,npf)in zip(proof,expected):
 assert rec['name']==name and list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);C=s.Matrix(rec['C']);B=Dinv*C*Dinv
 M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1])==43
 assert len(rec['selected_coordinates'])==12 and [C[j,k]for j,k in rec['selected_coordinates']]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and [list(ix)for ix in indices]==rec['pf_indices'];pp=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert pp==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']] and HH==[rr.from_expr(s.sympify(v))for v in rec['H']]
 F=(Z*B).applyfunc(s.expand)
 if name=='right_ruling':assert s.kronecker_product(pi,pi)*F==s.zeros(4,11)
 elif name=='tangent':
  assert F[:,10]==s.I*u[6]*tensor_quad(a*a);assert s.kronecker_product(pi,pi)*F.subs(u[6],0)==s.zeros(4,11)
 else:
  assert rec['powers']==[3,2,2,2,2,1];W=rec['witness'];assert len(W)==110 and all(len(row)==6 for row in W)
  for j,(h,e)in enumerate(zip(HH,rec['powers'])):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(pp,W)),rr.zero)==rr.from_expr(u[10]**e)*h
  assert s.kronecker_product(pi,pi)*F.subs(u[10],0)==s.zeros(4,11)
 report_cases.append({'name':name,'kernel_dimension':12,'pfaffian_count':npf,'selected_coordinates':rec['selected_coordinates'],'result':'excluded'});print('FULL_KERNEL_AND_UNIFORM_EXCLUSION_PASS',name,flush=True)
# The four pencil representatives have determinant restricted to a two-plane
# of rank 0 (two rulings), 2 (secant), or 1 (tangent).
x,y=s.symbols('x y');pencils=[s.Matrix([[x,y],[0,0]]),s.Matrix([[x,0],[y,0]]),s.diag(x,y),s.Matrix([[x,y],[y,0]])];assert [P.det()for P in pencils]==[0,0,x*y,-y*y]
assert 2**7>s.binomial(10,3)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All c1 scalar Nakayama +/-i projections U of dimension5 with Sym^2(L) contained in U contained in L*V for a two-dimensional linear subspace L.','pencil_orbits':['left ruling: double conic, excluded by previous theorem','right ruling: unconditional free quotient','secant: six polynomial identities force its quotient coefficient to vanish','tangent: actual square relation or free quotient'],'cases':report_cases,'secant_exponents':[3,2,2,2,2,1],'growth_obstruction':'free<c,d> in degree7 has dimension128 > target120','limitations':['The cases dim(U intersect Sym^2(L))=1 or2, finite base without four independent points, c0 and other global strata remain.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all full-binary line projections excluded')
