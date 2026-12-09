"""Allclosed cubic-discriminant exclusion: unit domains, local lifts, and one number field."""
from pathlib import Path
import sys,json,gzip,hashlib,time,itertools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from discriminant_curve_sources import fresh_discriminant_sources
from discriminant_curve_small_model import small_model_sources
from discriminant_closed_unit_domain import verify_unit_domain
from discriminant_closed_small_quotient import verify_small_generic_quotient
from discriminant_closed_fiber_minors import raw_small_sources,verify_point_profile
from discriminant_closed_quadratic_exception import verify_quadratic_exception
from discriminant_closed_cover import check_support,parameter_polynomial,verify_reciprocal_cover,key
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_all_closed_AS_exclusion';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
def read_json(k):
 p=ROOT/inp[k];raw=p.read_bytes();return json.loads(gzip.decompress(raw)if p.suffix=='.gz'else raw)
parent=json.loads((ROOT/inp['generic_input']).read_text());closed=json.loads((ROOT/inp['closed_threeL_certificate']).read_text());assert closed['status']=='PASS_ALLCLOSED_DISCRIMINANT_ORIGINAL_PUNIT_THREE_LINEAR_NECESSITIES'
generic=json.loads((ROOT/inp['generic_certificate']).read_text());assert generic['status']=='PASS_GENERIC_DISCRIMINANT_ORIGINAL_FOUR_REDUCED_CANDIDATES_ALL_NON_AS';constructed=json.loads((ROOT/inp['constructed_certificate']).read_text());assert constructed['simple_branch_A4_lower_bound']==37
factors=read_json('division_factors')['all_distinct_factors'];allowed={tuple(r['coefficients'])for r in factors};cover_input=read_json('cover_certificate');cover=verify_reciprocal_cover(factors,cover_input);print(cover['status'],time.monotonic()-st,flush=True)
source=fresh_discriminant_sources(ROOT);raw_small=raw_small_sources(source);small_literal=read_json('small_model_literal');small_data=small_model_sources(source,small_literal['conics']);assert raw_small['W']==small_data['W']
# Protect every additional division used by the open-domain model proof.
for degree in range(2,8):
 rec=read_json('large_coordinates_d'+str(degree))
 for row in rec['coordinates']:check_support(fmpq_poly(list(map(fmpq,row['d']))),allowed)
for rec in small_literal['identities']:check_support(parameter_polynomial(fmpq_mpoly(rec['common_denominator'],small_data['context'])),allowed)
q,s,f,z=small_data['context'].gens();variables=[s,f,z];mons=[]
for ix in itertools.combinations_with_replacement(range(3),3):
 m=small_data['context'].constant(1)
 for j in ix:m=m*variables[j]
 mons.append(m)
for ix in small_literal['source_basis_keys']:
 if ix<150:prior=source['Q'][ix//10].compose(q,*small_data['W'])*mons[ix%10]
 else:j,k=divmod(ix-150,3);prior=source['Pf'][j].compose(q,*small_data['W'])*variables[k]
 h,rem=divmod(prior,small_data['sources'][ix]);assert not rem;check_support(parameter_polynomial(h),allowed)
h,rem=divmod(source['P'].compose(q,*small_data['W']),small_data['P']);assert not rem;check_support(parameter_polynomial(h),allowed)
leading=[]
for poly,mon in zip(small_data['conics'],[(2,0,0),(0,2,0)]):
 cs={int(m[0]):c for m,c in poly.to_dict().items()if m[1:]==mon};p=fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)]);assert p;check_support(p,allowed);leading.append(p)
check_support(fmpq_poly([0,1,1]),allowed);assert cover['E_polynomial'].gcd(leading[0]*leading[1])==fmpq_poly([-1,1]);print('PASS_ALL_OPEN_DOMAIN_DIVISIONS_AND_CLOSED_LEADING_COEFFICIENTS',time.monotonic()-st,flush=True)
unit=verify_unit_domain(source,[ROOT/inp['large_coordinates_d'+str(j)]for j in range(2,8)],[ROOT/inp['pivot_transcript_d'+str(j)]for j in range(2,8)],parent['selected_Pf_indices'],factors);assert unit['dimensions']==[1,9,30,48,29,30,32,34]
small=verify_small_generic_quotient(raw_small,[ROOT/inp['small_coordinates_d'+str(j)]for j in range(2,6)],list(range(495)),inp['small_positive_minors']);assert small['dimensions']==[1,3,5,7,4,4]
quadratic=verify_quadratic_exception(source,read_json('quadratic_coordinates'),read_json('quadratic_metadata'))
metadata=read_json('finite_profiles')['records'];cases={tuple(r['factor']['coefficients']):r for r in metadata};finite=[];critical=[];qq=S.Symbol('qq')
for g in cover_input['remaining_factors']:
 coeff=list(map(fmpq,g['coefficients']));poly=S.Poly(sum(S.Rational(str(c))*qq**j for j,c in enumerate(coeff)),qq,domain=S.QQ);assert poly.is_irreducible
 if poly.degree()==1 and -coeff[0]/coeff[1]in[fmpq(1),fmpq(-1),fmpq(-2),fmpq(-1,2)]:critical.append(str(-coeff[0]/coeff[1]));continue
 rec=cases[tuple(g['coefficients'])];prime,a=rec['prime'],rec['root'];assert S.isprime(prime)
 assert sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime*pow(a,j,prime)for j,c in enumerate(coeff))%prime==0
 assert int(coeff[-1].numerator)%prime
 if g['coefficients']!=['1','-6','1']:
  large=verify_point_profile(source['Q'],source['Pf'],9,a,prime,7);assert large['dimensions']==[1,9,30,48,29,30,32,34]
  for old,new in zip(rec['large']['degree_minors'],large['degree_minors']):assert all(old[k]==new[k]for k in old)
  large_ranks=[r['rank']for r in large['degree_minors']]
 else:large_ranks=None;assert quadratic['status']=='PASS_EXACT_QUADRATIC_EXCEPTION_SIX_LINEAR_NECESSITIES'
 point_small=verify_point_profile(raw_small['Q'],raw_small['Pf'],3,a,prime,5);assert point_small['dimensions']==[1,3,5,7,4,4]
 for old,new in zip(rec['small']['degree_minors'],point_small['degree_minors']):assert all(old[k]==new[k]for k in old)
 finite.append({'factor_coefficients':g['coefficients'],'prime':prime,'root':a,'large_positive_ranks':large_ranks,'small_positive_ranks':[r['rank']for r in point_small['degree_minors']],'formal_Cramer_row_labels_verified':True});print('PASS_FINITE_POSITIVE_MINOR_LOCAL_LIFT_CERTIFICATE',g['coefficients'],time.monotonic()-st,flush=True)
assert len(finite)==28 and sorted(critical)==sorted(['1','-1','-2','-1/2'])and len(cases)==28
report={'status':'PASS_ALLCLOSED_CUBIC_DISCRIMINANT_NO_TARGET_AS_REGULAR_ALGEBRAS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'closed_three_linear_necessity_from_pinned_proof':True,'uniform_original_kernel_full_allclosed':True,'actual_unit_domain_replay':unit,'reciprocal_cover':{k:v for k,v in cover.items()if k not in ['E_keys','E_polynomial']},'raw_small_generic_quotient':small,'quadratic_exception':quadratic,'finite_closed_rank_certificates':finite,'known_empty_AS_strata':critical,'local_Cramer_lift_and_torsionfree_specialization_proof_required':True,'all_local_model_conic_leading_coefficients_units_outside_qone':True,'closed_growth_obstruction_by_finite_flat_conic_family_and_generic_A4_rank':37,'AS_count_at_every_closed_discriminant_coefficient_per_Nak_sign':0,'both_scalar_Nakayama_signs':True,'allclosed_candidate_scheme_reduced_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
