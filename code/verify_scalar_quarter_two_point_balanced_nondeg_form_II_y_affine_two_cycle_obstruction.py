"""Exact QQ(i)(r) replay of the original affine two-cycle obstruction."""
import sys,json,hashlib,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import sympy as s
from sympy.polys.rings import ring
import verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family as family
start=time.monotonic();r=family.r;K=family.K;R=family.relations.to_list();variables=s.symbols('p1 p2 p3 q1 q2 q3');A,*g=ring(variables,K);p=[A.one]+g[:3];q=[A.one]+g[3:]
equations=[]
import itertools
for pp,qq in [(p,q),(q,p)]:
 for col in range(6):equations.append(sum((qq[i]*pp[j]*R[4*i+j][col]for i,j in itertools.product(range(4),repeat=2)),A.zero))
ip=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_y_affine_two_cycle_obstruction.json';data=json.loads(ip.read_text());assert hashlib.sha256((ROOT/data['dependency']).read_bytes()).hexdigest()==data['dependency_sha256'];env={str(t):t for t in variables};env['r']=r
coefficients=[A.from_expr(s.sympify(co,locals=env))for co in data['coefficients_in_original_equation_order']];assert len(coefficients)==len(equations)==12
answer=sum((a*b for a,b in zip(coefficients,equations)),A.zero);assert answer==A.one
D=s.Poly(r*(r**3-8)*(r**3+8)*(3*r**3+8),r,domain=s.QQ_I);denominators=set()
for poly in coefficients:
 for co in poly.values():
  den=s.Poly(co.denom.as_expr(),r,domain=s.QQ_I);denominators.add(str(s.factor(den.as_expr())))
  while den.degree()>0:
   common=den.gcd(D);assert common.degree()>0;den=den.exquo(common)
report={'status':'PASS_ORIGINAL_QQI_R_AFFINE_TWO_CYCLE_UNIT_IDENTITY','scope':'Entire allowed candidate open with r³!=−8 has no p0=q0=1 affine two-cycle, by explicit sum of12 coefficient polynomials times original bilateral six relations equals1. Does not exclude boundary-chart cycles or AS4.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_input_count':12,'literal_coefficient_denominators':sorted(denominators),'open':'r*(r³-8)*(r³+8)*(3r³+8)!=0','finite_field_used':False,'CAS_required_for_this_replay':False,'seconds_for_unit_identity':time.monotonic()-start,'seconds_including_family_proofs':time.monotonic()-family.closed.start}
(ROOT/'certificates'/'scalar_quarter_two_point_balanced_nondeg_form_II_y_affine_two_cycle_obstruction_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_EXACT_ORIGINAL_ALL_PARAMETER_AFFINE_TWO_CYCLE_OBSTRUCTION',time.monotonic()-start,flush=True)
