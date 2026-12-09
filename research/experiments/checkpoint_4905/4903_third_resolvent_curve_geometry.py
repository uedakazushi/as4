"""Exact third quadratic class-cover geometry; no global J quotient claim."""
from pathlib import Path
import sys,json,time
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,str(Path('code').resolve()))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();hs=S.Symbol('h');base=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(base,2);h=K(base(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;L=1+alpha;c=25-35*r/2;b=delta**3;u=h**3;y=L*h+delta/h**2;H=delta/h**2;assert c*L==10*delta and c*c==25*b/2 and c*c-4*b==17*b/2
R4=H**4-4*H**3*y+3*H*H*y*y-6*H+2*y;Q=h**6+c*h**3+b;assert R4==2*L*h**(-5)*Q
data=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));ctx=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
def split(text):
 out={(2,0):K.zero,(1,0):K.zero,(0,2):K.zero,(0,0):K.zero}
 for(es,ef,eh,ey,et),co in fmpq_mpoly(text,ctx).to_dict().items():
  if et:continue
  out[(int(es),int(ef))]+=K(int(co.numerator))/int(co.denominator)*H**int(eh)*y**int(ey)
 return[out[e]for e in [(2,0),(1,0),(0,2),(0,0)]]
(a1,b1,c1,d1),(a2,b2,c2,d2)=[split(text)for text in data['quadrics']];assert not d2;A=a1*c2-a2*c1;B=b1*c2-b2*c1;C=d1*c2;discriminant=B*B-4*A*C;T=H*H*(H+y)**2*(2*H**3-H*H*y+1)**2;assert T and discriminant==T*T*R4 and full_norm(discriminant)
elliptic_discriminant=16*b*b*(c*c-4*b);assert elliptic_discriminant==136*delta**9;j=256*(c*c-3*b)**3/(b*b*(c*c-4*b));assert j==K(438976)/17;scale=c/5;assert c/scale==5 and b/(scale*scale)==2
def encode_base(q):return{'real':str(q.real),'imag':str(q.imag),'den':str(q.den)}
def encode(q):return[encode_base(q.a),encode_base(q.b)]
report={'status':'PASS_EXACT_THIRD_QUADRATIC_RESOLVENT_GENUS3_CURVE_AND_ORDER3_ELLIPTIC_QUOTIENT','constant_field':'r^2=2,alpha=3+2r,delta=3-2r','coefficient_c':'25-(35/2)*r','coefficient_b':'delta^3=99-70r','fresh_original_q1_q2_third_discriminant_factorization_verified':True,'third_discriminant_equals':'T^2*2*(1+alpha)*h^(-5)*(h^6+c*h^3+delta^3)','T':encode(T),'hyperelliptic_model_over_algebraically_closed_constants':'Z^2=h*(h^6+c*h^3+delta^3)','squarefree_degree7_argument':'delta is a unit and c^2-4*delta^3=(17/2)*delta^3 != 0, so h and the two distinct nonzero cubic-root triples are seven distinct roots.','smooth_projective_genus':3,'order3_automorphism':'(h,Z)->(zeta*h,zeta^2*Z), zeta^3=1','quotient_map':'u=h^3,Y=h*Z','elliptic_quotient':'Y^2=u*(u^2+c*u+delta^3)','elliptic_discriminant':'136*delta^9','elliptic_j_invariant':'438976/17','standard_constant_curve_up_to_constant_twist':'Y^2=X^3+5*X^2+2*X','actual_global_projection_reflection_J_action_or_full_AS_moduli_quotient_proved':False,'all_closed_curve_AS_classification_proved':False,'seconds':time.monotonic()-st};Path('work/4903_third_resolvent_curve_geometry_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
