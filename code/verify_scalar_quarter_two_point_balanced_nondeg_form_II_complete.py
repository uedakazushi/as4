"""Whole original second-form classification: exact chart gluing.

The global closed-chart classification and all boundary/axis/existence/iso
results are pinned proved dependencies, not freshly replayed here. Recompute
all polynomial gluing identities, chart intersections and moduli descent.
"""
from pathlib import Path
import json,hashlib,time
import sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for dep in literal['proved_dependencies']:
 for k in ['certificate','proof']:
  assert hashlib.sha256((ROOT/dep[k]).read_bytes()).hexdigest()==dep[k+'_sha256']
 assert json.loads((ROOT/dep['certificate']).read_text())['status']==dep['expected_status']
x,r,y,xi,eta,alpha,beta,zeta=s.symbols('x r y xi eta alpha beta zeta');Y=(x*x-r*r)/4;X=x*Y;E=Y**3;H1=(x+3*r)*(x*x-r*r)-8;H2=(x+r)*(x-r)**2-8;delta=r*(x*x-r*r)*H1*H2;D=X**2-4*E;L=E-X+1;C=9*E-2*X**2-X+1
assert s.expand(D-Y**2*r**2)==0 and s.expand(C-L+2*D)==0
assert s.expand(H1*H2*H1.subs(r,-r)*H2.subs(r,-r)-4096*L*C)==0
assert s.expand((xi**2-4*eta-y*y*(x*x-4*y)).subs({xi:x*y,eta:y**3}))==0
t=s.symbols('t');assert s.expand((xi+2*t)**2-(xi**2-4*eta)-4*(t*t+xi*t+eta))==0
# The L=C=0 intersection lies on D=0, so no missing overlap at D nonzero.
assert s.expand((9*eta-2*xi**2-xi+1)-(eta-xi+1)+2*(xi**2-4*eta))==0
xL=y*y+1/y;rL=1/y-y*y
assert s.cancel(xL*xL-rL*rL-4*y)==0
assert s.cancel(H1.subs({x:xL,r:rL})-8*(1-y**3))==0
assert s.cancel(H2.subs({x:xL,r:rL})-8*(y**3-1))==0
assert s.cancel(H2.subs({x:xL,r:-rL}))==0
xC=xi/y;rC=(xi-2)/(3*y);rel=9*y**3-2*xi**2-xi+1
for expr in [xC*xC-rC*rC-4*y,H1.subs({x:xC,r:rC})-8*(xi-2),H2.subs({x:xC,r:rC})-8*(xi-2)/3,H1.subs({x:xC,r:-rC})]:
 num,den=s.fraction(s.cancel(expr));assert s.rem(num,rel,y)==0
assert s.expand(H1.subs(x,0)+(3*r**3+8))==0 and s.expand(H2.subs(x,0)-(r**3-8))==0
K1=beta*(alpha+3)*(alpha**2-1)-8;K2=beta*(alpha+1)*(alpha-1)**2-8
assert s.rem(s.expand(delta.subs(x,alpha*r)-beta*(alpha**2-1)*K1*K2),r**3-beta,r)==0
# All three invariants descend under the full proved mu3 isomorphism action.
for expr in [H1.subs({x:zeta**2*x,r:zeta**2*r})-H1,H2.subs({x:zeta**2*x,r:zeta**2*r})-H2,delta.subs({x:zeta**2*x,r:zeta**2*r})-delta,(zeta**2*r)**3-r**3,(zeta**2*x)*(zeta**4*Y)-x*Y,(zeta**4*Y)**3-Y**3]:
 assert s.rem(s.expand(expr),zeta**3-1,zeta)==0
report={'status':'PASS_COMPLETE_ORIGINAL_SECOND_FORM_ALL_PARAMETERS_AS_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'proved_dependencies_pinned':len(literal['proved_dependencies']),'dependency_verifiers_freshly_replayed_here':False,'exact_polynomial_gluing_recomputed':True,'generic_R_all_closed_dependency':True,'all_axes_and_D_L_C_boundaries_covered':True,'L_C_overlap_on_D_zero_verified':True,'models':'A_y, all y; B(x,r), delta=r(x^2-r^2)H1H2 nonzero, projection y=(x^2-r^2)/4','all_models_Koszul_AS_dimension4_Hilbert':'1/(1-t)^4','A_family_isomorphism':'yprime^3=y^3','B_family_isomorphism':'(xprime,rprime)=(zeta^2*x,zeta^2*r), zeta^3=1','families_pairwise_disjoint':True,'B_canonical_invariants':['alpha=x/r','beta=r^3'],'B_canonical_domain':'beta*(alpha^2-1)*K1*K2 nonzero','A_canonical_invariant':'gamma=y^3, arbitrary','fixed_projection_count_formula':'indicator(x=0) + number of r with r^2=x^2-4y and delta(x,r) nonzero','graded_automorphism_groups':'A_0: Gm x mu3; every other model: Gm','fixed_scalar_Nakayama_sign':True,'all_original_second_form_parameter_values_classified':True,'global_AS4_classification_complete':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'])
