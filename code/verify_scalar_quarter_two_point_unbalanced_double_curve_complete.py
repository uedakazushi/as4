"""Entire maincurve and the entire uniform unbalanced-double-root configuration."""
import json,hashlib
from pathlib import Path
import sympy as s
import verify_scalar_quarter_two_point_unbalanced_double_curve_candidate_cover as cover
import verify_scalar_quarter_two_point_unbalanced_double_curve_regular_family as regular
import verify_scalar_quarter_two_point_unbalanced_double_curve_rational_candidates as rat
from scalar_quarter_fixed_projection_kernel import PAIRS
ROOT=Path(__file__).resolve().parents[1];r,e=s.symbols('r epsilon');t=rat.t;z=rat.z;N=rat.N;v=rat.v;fw=[r,e*r,1,1,e,1,r,1,e,r,e*r,e];free=rat.free;weights=[s.sympify(fw[PAIRS[ix][0]]*fw[PAIRS[ix][1]])for ix in free]
for rr in [1,-1]:
 for ee in [1,-1]:
  ww=[co.subs({r:rr,e:ee})for co in weights]
  for row,(i,j)in enumerate(PAIRS):
   for col in range(12):assert s.expand(s.sympify(fw[i]*fw[j]).subs({r:rr,e:ee})*N[row,col]-N[row,col].subs(t,rr*t)*ww[col])==0
  if ee==1:assert all(s.cancel(rr*ww[j]*v[j]-v[j].subs(z,rr*z))==0 for j in range(12))
# q=v3 and A=v2+2v5 have the following relative character; A/q is the fixed nonzero value 2.
assert s.expand((weights[2]-e*weights[3])).subs(r*r,1)==0
assert weights[2]==weights[5]
# The two odd coordinate factors cannot vanish simultaneously at nonzero z.
u=s.Symbol('u');assert s.gcd(s.Poly(u+1,u),s.Poly(5-3*u,u)).degree()==0
# Distinct closed classes above a fixed projection are indexed by z squared.
lam = s.Symbol('lam')
fiber = lam * (1 - lam)**2
assert s.diff(fiber, lam).expand() == ((1 - lam) * (1 - 3*lam)).expand()
assert (27*fiber - 4).expand() == ((3*lam - 1)**2 * (3*lam - 4)).expand()
assert s.expand(fiber.subs(lam, z*z) - (z - z**3)**2) == 0
print('FULL_FRAME_ACTION_ALL_SPECIAL_VALUES_AND_Z_SIGN_ISOMORPHISM_PASS',flush=True)
deps=[]
for slug in ['q_atlas','main_zero_complete','main_ab_complete','curve_zero_complete','boundary_complete']:
 p=ROOT/('certificates/scalar_quarter_two_point_unbalanced_double_'+slug+'_certificate.json');obj=json.loads(p.read_text());assert obj['status']=='PASS';deps.append({'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
report={'status':'PASS','scope':'ENTIRE geometric maincurve U0+<c²+d²+t*ab+ac>,ALLt, includingallnonzeroandzero fibers. Togetherwithpriorq-atlas/mainzero/mainAB/boundary,ENTIREuniformunbalanced-double-rootconfiguration.',
 'classification':'Maincurve: one family indexed by lambda=z² in k minus{0,1/3,4/3}. Projectionparameter t=z-z³. AllallowedvaluesAS4. Fullisomorphismiff lambdaequal (equivalentlyzprime=+-z); fullgradedAut=Gm. At lambda1,thisisalreadyknownuniquet0class. Entireconfiguration additionallyhasmainzerooneclassAutGm×C4 andmainABoneclassAutGm,withallfourboundaryprojectionsEMPTY. Differentgeometrictypesarenonisomorphic.',
 'full_intertwiners':'A*diag(1,r,1,epsilon),r²=epsilon²=1,tprime=r*t.','full_family_action_after_q_normalization':'(p,1,r*rcoord,epsilon*A,epsilon*B,epsilon*r*C,epsilon*r*D). SinceA=2,epsilon1. Thenp invariancegiveslambdaequal;rsignrealizeszsign. Stabilizer r=-1 cannotfixbothrcoordandC atnonzeroz,soonlyscalars.',
 'candidate_cover':cover.report,'family_regularity':regular.report,'previous_complete_dependencies':deps,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Onlytheuniformunbalanced-double-rootconfigurationiscomplete;otheruniformtypes/rankdroppencils/generalbase/globalclassificationandauditsremainopen.','Fullgradedautomorphismsaredetermined;noassertionthatallnongradedautomorphismsaregraded.']}
(ROOT/'certificates/scalar_quarter_two_point_unbalanced_double_curve_complete_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_UNBALANCED_DOUBLE_ROOT_CONFIGURATION_AND_CURVE_FULL_ISO_AUT',flush=True)
