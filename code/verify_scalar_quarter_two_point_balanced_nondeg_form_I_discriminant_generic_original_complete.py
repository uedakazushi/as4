"""Fresh original sources, complete graded quotients, and literal model identities."""
from pathlib import Path
import sys,json,gzip,hashlib,time
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from discriminant_curve_sources import fresh_discriminant_sources
from univariate_commutative_quotient_certificate import verify_quotients
from discriminant_curve_small_model import verify_small_model
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_generic_original_complete';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
family=json.loads((ROOT/inp['family_input']).read_text());a,b,c,d=Y;fresh=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+5*a*a+S.Rational(17,4)*a*c],(),());assert fresh['uniform_constraint_rank']==54;pc=fmpq_mpoly_ctx.get(('x','y','t'))
def fixed_coefficient(s):return sum((v*fmpq(5)**int(m[0])*fmpq(17,4)**int(m[1])for m,v in fmpq_mpoly(s,pc).to_dict().items()if not m[2]),fmpq(0))
N=S.Matrix([[S.Rational(str(fixed_coefficient(s)))for s in row]for row in family['global_kernel_numerator']]);assert N[family['compact_free_rows'],:]==S.eye(12)and fresh['kernel']*N[fresh['free_rows'],:]==N
print('PASS_FRESH_CLOSED_R2_FULL_CYCLIC_KERNEL_RANK54',time.monotonic()-st,flush=True)
# Previously proved plane identities restrict because all denominator functions are nonzero.
plane=json.loads((ROOT/inp['plane_input']).read_text());assert plane['family_input']==inp['family_input']and plane['literal_data']==inp['plane_literal'];literal=json.loads(gzip.decompress((ROOT/inp['plane_literal']).read_bytes()));xy=fmpq_mpoly_ctx.get(('x','y'));r=fmpq_poly([0,1]);rx=r**3+2;ry=2*r**3+1;restricted=[]
for rec in literal['records']:
 p=fmpq_mpoly(rec['common_denominator'],xy);dx,dy=map(int,p.degrees());shift=dx+2*dy;out=fmpq_poly([])
 for (i,j),co in p.to_dict().items():out=out+co*rx**int(i)*ry**int(j)*r**(shift-int(i)-2*int(j))
 assert out;valuation=next(j for j,c in enumerate(out.coeffs())if c);out=out//r**valuation;assert out.degree()==219;restricted.append({'target_key':rec['target_key'],'nonzero_restricted_denominator_degree':out.degree()})
print('PASS_UNCONDITIONAL_RESTRICTED_THREE_LINEAR_NECESSITIES',time.monotonic()-st,flush=True)
data=fresh_discriminant_sources(ROOT);paths=[ROOT/inp['coordinates_d'+str(j)]for j in range(2,8)];graded=verify_quotients(data,paths,inp['selected_Pf_indices'],inp['positive_minors']);assert graded['dimensions']==[1,9,30,48,29,30,32,34]
small_literal=json.loads((ROOT/inp['small_model_literal']).read_text());small=verify_small_model(data,small_literal);print(small['status'],time.monotonic()-st,flush=True)
parent=json.loads((ROOT/inp['constructed_input']).read_text());assert parent['family_input']==inp['family_input'];parent_cert=json.loads((ROOT/inp['constructed_certificate']).read_text());assert parent_cert['status']=='PASS_GENERIC_DISCRIMINANT_ALL_CONSTRUCTED_POINTS_NON_AS'and parent_cert['simple_branch_A4_lower_bound']==37
# Independently identify the four reduced conic points with the original non-AS model.
k,qq,ss,ff,zz,ll=S.symbols('kk qq ss ff zz ll');read=lambda z:S.sympify(z.replace('^','**'),locals={'kk':k,'qq':qq,'ss':ss,'ff':ff,'zz':zz,'ll':ll});V=list(map(read,parent['simple_model']['original_coordinates']));free=[0,1,3,4,5,6,8,9,11];U=[V[0]+2*V[7]]+[V[j]for j in free[1:]];W=[S.cancel(k**(2*a)*v)for a,v in zip(data['weights'],U)];qval=k**6
q,w0,w1,w2,w3,w4,w5,w6,w7,w8=S.symbols('q w0 w1 w2 w3 w4 w5 w6 w7 w8');L=[w0-2*w4,2*q*(q+1)*w1+(1-7*q*q)*w3-q*q*w8,2*(q+1)*w2+(-5*q*q-6*q+5)*w3+q*q*w8,(-q*q-4*q+3)*w3+4*(q+1)*w5+q*q*w8,(q*q+4*q-3)*w3+4*q*(q+1)*w6-q*q*w8,w7-q*w4];sub=dict(zip([q,w0,w1,w2,w3,w4,w5,w6,w7,w8],[qval]+W));assert all(S.cancel(p.subs(sub,simultaneous=True))==0 for p in L)
AA=3*qq**3-7*qq**2+3*qq+1;BB=4*qq**3-2*qq**2+4*qq-2;norm=AA*AA-qq*BB*BB;assert norm;aa=qq**2*(-(qq-1)*AA-2*qq*BB)/norm;bb=qq**2*((qq-1)*BB+2*AA)/norm;cc=qq**2*((qq-1)*AA-2*qq*BB)/norm;dd=qq**2*(-(qq-1)*BB+2*AA)/norm;assert bb
expected=[(ss-aa*zz)**2-qq*bb*bb*zz*zz,ff*ff-2*cc*dd/bb*ss*zz-(cc*cc+qq*dd*dd-2*cc*dd*aa/bb)*zz*zz]
for j,string in enumerate(small_literal['conics']):
 poly=read(string);lead=S.Poly(poly,ss,ff,zz).coeff_monomial(ss*ss if j==0 else ff*ff);assert lead and S.cancel(poly-lead*expected[j])==0;assert S.cancel(poly.subs({qq:qval,ss:W[3],ff:W[4],zz:W[8]},simultaneous=True))==0
assert S.cancel(W[3]-W[3].subs(k,-k))and W[4]and W[8]==1
print('PASS_ALL_FOUR_ORIGINAL_CONSTRUCTED_POINTS_IDENTIFIED',time.monotonic()-st,flush=True)
report={'status':'PASS_GENERIC_DISCRIMINANT_ORIGINAL_FOUR_REDUCED_CANDIDATES_ALL_NON_AS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fresh_closed_cyclic_rank':54,'generic_full_cyclic_kernel_dimension':12,'unconditional_restricted_three_linear_necessity':restricted,'fresh_original_Q_and_Pf_sources':[15,495],'exact_graded_quotient':graded,'six_extra_linears_necessary_by_P_squared_membership':True,'literal_small_model_identities':small,'original_candidate_scheme_geometric_length':4,'original_candidate_scheme_reduced':True,'all_original_candidates_in_prior_constructed_model':True,'A4_lower_bound_each':37,'AS_count_per_scalar_Nak_sign':0,'both_scalar_Nakayama_signs':True,'allclosed_discriminant_curve_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
