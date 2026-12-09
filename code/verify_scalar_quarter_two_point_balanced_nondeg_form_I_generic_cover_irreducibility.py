"""Exact specialization and independent squareclasses for the degree12 cover.
Geometric-integrality lifting uses finite etale normality, as proved in the text.
No finite-field discovery input is used.
"""
from pathlib import Path
import hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];st=time.monotonic()
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_cover_irreducibility'
ip=ROOT/'research_inputs'/(SLUG+'.json');D=json.loads(ip.read_text())
for dep in D['dependencies']:assert hashlib.sha256((ROOT/dep['path']).read_bytes()).hexdigest()==dep['sha256']
parent=json.loads((ROOT/D['dependencies'][0]['path']).read_text())
src=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex')
ctx=fmpq_mpoly_ctx.get(('s','f','y'),ordering='lex');s,f,y=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0)
q=[fmpq_mpoly(p,src).compose(s,f,one,y,zero)for p in parent['quadrics']]
A=fmpq_mpoly(D['A'],ctx);B=fmpq_mpoly(D['B'],ctx);C=fmpq_mpoly(D['C'],ctx);disc=fmpq_mpoly(D['discriminant'],ctx)
T=A*s*s+B*s+C;L=(3*y-5)*f*f+(y-7)*s*s
co=fmpq_mpoly(D['q1_second_coefficient'],ctx);q2scalar=fmpq_mpoly(D['q2_scalar'],ctx)
# This invertible triangular change verifies equality of the two ideals over K(y).
assert 2*(3*y-5)*q[0]==-T+co*L
assert q[1]==q2scalar*L
assert B*B-4*A*C==disc
rnum=fmpq_mpoly(D['second_squareclass_numerator'],ctx);rden=fmpq_mpoly(D['second_squareclass_denominator'],ctx)
assert rnum==7-y and rden==3*y-5
assert disc*rnum==-4*(y-7)*(y-3)**2*(y+1)**3*(3*y-5)
def valuation(p,a):
 n=0;factor=y-a
 while p:
  z,r=divmod(p,factor)
  if r:return n
  p=z;n+=1
 raise AssertionError('zero polynomial valuation')
parities=[];valuations=[]
for a in D['valuation_points']:
 pair=[valuation(disc,a),valuation(rnum,a)-valuation(rden,a)]
 valuations.append(pair);parities.append([n%2 for n in pair])
assert parities==D['expected_parities']==[[1,0],[0,1]]
# C is nonzero, hence s is a unit in the quadratic field; f/s is available.
assert C and A and q2scalar and 3*y-5
# The cubic is linear in x with relatively prime coefficients h and h^3-y*h^2-1.
# Its constant term at h=0 is -1; the Gauss lemma argument works over every char0 K.
cubic=fmpq_mpoly_ctx.get(('h','x','y'),ordering='lex');hh,xx,yy=cubic.gens();F=hh**3-yy*hh**2+xx*hh-1
assert F.derivative(1)==hh
assert F.compose(cubic.constant(0),xx,yy)==cubic.constant(-1)
R={'status':'PASS_FIRST_FORM_GEOMETRICALLY_INTEGRAL_CONSTRUCTED_DEGREE12_COMPONENT','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'computation_status':'passed','audit_status':'pending','novelty_status':'search_performed_priority_unconfirmed','specialization_original_two_quadrics_exact':True,'triangular_ideal_equivalence_over_K_y':True,'discriminant_identity_exact':True,'valuations':valuations,'valuation_parities':parities,'line_function_field_degree':4,'line_field_description':'K(y)(sqrt((y+1)*(3*y-5)),sqrt((7-y)/(3*y-5)))','geometric_integrality_argument':'Finite etale rank4 model over a nonempty open of regular (h,y,t)-base containing (1,0,0); every connected component surjects onto base. Restriction to h1,t0 has integral generic fiber, so one component, hence integral. Applies after any algebraically closed char0 base change. Cubic base field degree3 and h-recovery give degree12 irreducible constructed component.','limitations':['No exclusion of other candidate components.','No claim of AS regularity at all closed parameters.','Independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(R,ensure_ascii=False,indent=2)+'\n');print(R['status'],R['seconds'],flush=True)
