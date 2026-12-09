"""All extra quadrics over the uniform unbalanced triple-root configuration are excluded."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_triple_complete';a,b,c,d=Y;U0=[a*c,a*d,b*d-a*a,c*d-a*b,d*d]
def quotient(Q):
 P=s.Poly(s.expand(Q),*Y)
 return s.Matrix([P.coeff_monomial(a*a)+P.coeff_monomial(b*d),P.coeff_monomial(a*b)+P.coeff_monomial(c*d),P.coeff_monomial(b*b),P.coeff_monomial(b*c),P.coeff_monomial(c*c)])
B,gamma,kappa=s.symbols('B gamma kappa');sub={a:a+B*d,b:b-2*B*a+gamma*d,c:c-B*b+B*B*a+kappa*d,d:d};G=s.Matrix.hstack(*[s.Matrix([s.Poly(sub[yy],*Y).coeff_monomial(z) for z in Y]) for yy in Y]);assert G.det()==1
assert all(quotient(Q.subs(sub,simultaneous=True))==s.zeros(5,1) for Q in U0)
x,y,u,v,w=s.symbols('x y u v w');Q=x*a*a+y*a*b+u*b*b+v*b*c+w*c*c;image=quotient(Q.subs(sub,simultaneous=True));expected=s.Matrix([x-B*y+(4*B*B+2*gamma)*u+(kappa-2*B**3-B*gamma)*v+(B**4-2*B*kappa)*w,y-4*B*u+(3*B*B+gamma)*v+(2*kappa-2*B**3)*w,u-B*v+B*B*w,v-2*B*w,w]);assert (image-expected).applyfunc(s.expand)==s.zeros(5,1)
J=image[:2,:].jacobian([gamma,kappa]);det=s.factor(J.det());assert det==4*u*w-v*v;assert (J*J.adjugate()-det*s.eye(2)).applyfunc(s.expand)==s.zeros(2)
constant=image[:2,:].subs({gamma:0,kappa:0});solution=-J.adjugate()*constant/det;assert (image[:2,:].subs({gamma:solution[0],kappa:solution[1]},simultaneous=True)).applyfunc(s.cancel)==s.zeros(2,1)
assert s.cancel(image[2].subs(w,0).subs(B,u/v))==0
assert s.cancel(image[3].subs(B,v/(2*w)))==0 and s.cancel(image[2].subs(B,v/(2*w))-(4*u*w-v*v)/(4*w))==0
A,D=s.symbols('A D',nonzero=True);torus={a:A*a,b:A*A/D*b,c:A**3/D**2*c,d:D*d};assert all(quotient(Q.subs(torus,simultaneous=True))==s.zeros(5,1) for Q in U0)
# The coefficient ratio w/u scales by A²/D², so algebraic closedness normalizes both nonzero coefficients.
for quad,expected in [(b*b,A**4/D**2*b*b),(c*c,A**6/D**4*c*c)]:assert s.expand(quad.subs(torus,simultaneous=True)-expected)==0
records=[]
for name,quad in [('bc',b*c),('square_sum',b*b+c*c)]:
 for axis in Y:
  variables=[z for z in Y if z!=axis];actual=list(s.groebner([Q.subs(axis,1) for Q in U0+[quad]],*variables));expected=[1] if axis in [a,d] else [a,d,c if name=='bc' else c*c+1] if axis==b else [a,d,b if name=='bc' else b*b+1];assert actual==list(s.groebner(expected,*variables))
 data=reconstruct(U0+[quad]);assert data['kernel'].cols==12;record=necessary_chart(data,{},[],name,SLUG,'UNBALANCED_TRIPLE_ALL_Q_QQ_UNIT_PASS',unit=True,timeout=60);records.append(record)
report={'status':'PASS','scope':'Entire uniform unbalanced triple-root marked U0=<ac,ad,bd-a²,cd-ab,d²>,S=<a,d>, all q with two reduced basepoints. Scalar +/-i,c0.',
 'conclusion':'No AS4 objects exist at ANY extra quadric. ModU0 q=x*a²+y*ab+u*b²+v*bc+w*c², v²-4uw!=0. Verified determinant1 normalizer shears kill x,y using a coefficient determinant4uw-v²; Borel shear/torus reduce the binary form to bc or b²+c². Both full rank-six candidate ideals are strict QQ units.',
 'global_normalizer_shear':'a->a+B*d,b->b-2B*a+gamma*d,c->c-B*b+B²*a+kappa*d,d->d','coefficient_elimination_determinant':str(det),'case_w_zero':'vunit,B=u/v gives bc after eliminatingx/y','case_w_nonzero':'B=v/(2w) gives diagonal nondegenerate binary form, torus/overallscale normalize b²+c²',
 'original_full_QQ_units':records,'both_kernel_dimensions':12,'base_scheme':'Both representatives exactlytwo reducedpoints;nondegeneratebinaryrestrictionandoriginallinearizationsalsoensurefullqdomain.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Only one of six uniform marked configurations. Four other unclassified extraQ configurations and rank-dropping pencils remain.','General onepoint/fatdouble/empty/global AS4 classification and independent audits remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS WHOLE_UNBALANCED_TRIPLE_ROOT_EXTRA_QUADRIC_CLASSIFICATION_EMPTY',flush=True)
