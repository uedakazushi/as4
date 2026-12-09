"""Exclude c1 line-supported projections containing all binary quadrics of the line ideal."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_nondegenerate_pencil_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]]);report_cases=[]
expected=[('coordinate',[a*a,b*b,a*d,b*c,b*d],9,87),('mixed',[a*a,b*b,(a-b)*c,a*d,b*d],9,151),('invertible',[a*a,b*b,a*c-b*d,a*d,b*c],7,113)]
for rec,(name,U,n,npf)in zip(proof,expected):
 u=s.symbols("u:"+str(n))
 assert rec['name']==name and list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);C=s.Matrix(rec['C']);B=Dinv*C*Dinv
 M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1])==55-n
 assert len(rec['selected_coordinates'])==n and [C[j,k]for j,k in rec['selected_coordinates']]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and [list(ix)for ix in indices]==rec['pf_indices'];pp=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert pp==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']] and HH==[rr.from_expr(s.sympify(v))for v in rec['H']]
 F=(Z*B).applyfunc(s.expand)
 if name=='coordinate':targets=[rr.from_expr(u[6])*h**e for h,e in zip(HH,[1,1,1,1,2,1])]
 elif name=='mixed':targets=[rr.from_expr(u[3]**2)*HH[0],rr.from_expr(u[6]**2)*HH[0]**2,rr.from_expr(u[7]**2)*HH[0]**2]+[h**2 for h in HH[1:]]
 else:targets=[rr.from_expr(v)*HH[0]for v in[u[3],u[6]]]+[h**e for h,e in zip(HH[1:],[2,3,3,2,2])]
 W=rec['witness'];assert len(W)==npf and all(len(row)==len(targets)for row in W)
 for j,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(pp,W)),rr.zero)==target
 if name=='coordinate':
  assert F.subs(u[6],0)[:,10]==s.I*u[5]*tensor_quad(b*b);assert s.kronecker_product(pi,pi)*F.subs({u[6]:0,u[5]:0})==s.zeros(4,11)
 elif name=='mixed':assert s.kronecker_product(pi,pi)*F.subs({u[3]:0,u[6]:0,u[7]:0})==s.zeros(4,11)
 else:assert s.kronecker_product(pi,pi)*F.subs({u[3]:0,u[6]:0})==s.zeros(4,11)
 # All graphs into the missing binary quadratic ab are removable by shears.
 xa,xb,ya,yb=s.symbols('xa xb ya yb');sub={c:c+xa*a+xb*b,d:d+ya*a+yb*b};changes=[s.expand(q.subs(sub,simultaneous=True)-q).coeff(a,1).coeff(b,1)for q in U[2:]];assert s.Matrix(changes).jacobian([xa,xb,ya,yb]).rank()==3
 report_cases.append({'name':name,'kernel_dimension':n,'pfaffian_count':npf,'identity_count':len(targets),'selected_coordinates':rec['selected_coordinates'],'shear_ab_coefficients':list(map(str,changes)),'result':'excluded'});print('FULL_KERNEL_UNIVERSAL_IDENTITIES_AND_EXCLUSION_PASS',name,flush=True)
assert 2**7>s.binomial(10,3)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All c1 scalar Nakayama +/-i projections U of dimension5 contained in L*V with U intersect Sym^2(L) a binary-quadratic pencil with nondegenerate annihilator (equivalent to span(a^2,b^2)).','projection_orbits':['coordinate rank-one mixed annihilator','noncoordinate rank-one mixed annihilator','rank-two mixed annihilator'],'cases':report_cases,'growth_obstruction':'free<c,d> in degree7 has dimension128 > target120','limitations':['The degenerate binary pencil, intersection dimension1, finite base without four independent points, c0 and other global strata remain.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all nondegenerate-binary-pencil line projections excluded')
