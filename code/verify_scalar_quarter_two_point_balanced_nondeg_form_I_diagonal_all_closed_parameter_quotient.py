"""Allclosed truncated Hilbert stratification of the commutative diagonal parameter model."""
from pathlib import Path
import gzip,hashlib,json,sys,time
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_closed_unit_domain import verify_diagonal_unit_domain
from diagonal_two_basis_cover import verify_two_basis_cover
from diagonal_fixed_quotient_certificate import verify_fixed_quotients
from discriminant_closed_fiber_minors import verify_point_profile
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_parameter_quotient';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
def read_data(key):
 p=ROOT/inp[key];return json.loads(gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_text())
parent=read_data('three_linear_certificate');assert parent['status']=='PASS_ALLCLOSED_DIAGONAL_AND_XCUBE_YCUBE_ORIGINAL_PUNIT_THREE_LINEAR_NECESSITIES';assert parent['full_closed_cyclic_kernel_dimension']==12
inventories=[read_data('unit_inventory_'+str(j))for j in [0,1]];cover=verify_two_basis_cover(*inventories);expected=read_data('cover_certificate')
assert cover['common_factor_count']==24 and cover['E_degree']==32 and cover['complement_degrees']==[4791,3021];assert cover['nonzero_modular_resultant']==493013990404448804;assert cover['E_coefficients']==expected['E_coefficients'];assert [cover['basis1_factors'],cover['basis2_factors']]==[583,450]
n=fmpq_poly([0,1]);E=n
for a in [fmpq(1),fmpq(1,3),fmpq(2),fmpq(3),fmpq(3,2)]:E=E*(n*n-a*a)
for b in [fmpq(4),fmpq(5),fmpq(6),fmpq(7),fmpq(9,2)]:E=E*(n-b)
for h in [n*n-3,n*n-6,n*n+1,n*n+fmpq(3,4),n*n-2*n-4,n*n-2*n-7,n*n-fmpq(5,4)*n-fmpq(25,4),n*n+fmpq(2,3)*n+1]:E=E*h
assert list(map(str,E.coeffs()))==cover['E_coefficients'];print('PASS_EXACT_TWO_BASIS_COVER_AND_LITERAL_EXCEPTION_POLYNOMIAL',time.monotonic()-st,flush=True)
unit_reports=[]
for j,permutation in [(0,None),(1,[4,0,7,2,8,5,1,6,3])]:
 source=fresh_diagonal_sources(ROOT,permutation);coordinates=[ROOT/inp['coordinates_'+str(j)+'_d'+str(d)]for d in [2,3,4]];pivots=[ROOT/inp['pivots_'+str(j)+'_d'+str(d)]for d in [2,3,4]];r=verify_diagonal_unit_domain(source,coordinates,pivots,list(range(495)),inventories[j]['factors'],4);assert r['dimensions']==[1,9,30,47,24];unit_reports.append(r);print('PASS_FULL_ORIGINAL_CLOSED_UNIT_DOMAIN',j,time.monotonic()-st,flush=True)
source=fresh_diagonal_sources(ROOT);finite=read_data('finite_profiles');assert finite['unresolved']==[] and len(finite['records'])==24;remaining={tuple(rec['coefficients'])for rec in cover['common_factors']};finite_reports=[];nn=S.Symbol('n');critical={('-1','1'),('1','1'),('-3','1')}
for rec in finite['records']:
 key=tuple(rec['factor_coefficients']);assert key in remaining;remaining.remove(key);g=S.Poly.from_list([S.Rational(c)for c in reversed(key)],nn);assert g.is_irreducible
 if key in critical:assert rec['status']=='EXACT_QQ_SPECIAL_STRATUM_ALREADY_LITERAL_CERTIFIED';continue
 p=rec['prime'];a=rec['root'];assert S.isprime(p);cs=[]
 for c in key:
  z=fmpq(c);assert int(z.denominator)%p;cs.append(int(z.numerator)*pow(int(z.denominator),-1,p)%p)
 gg=nmod_poly(cs,p);assert gg.degree()==g.degree()and gg(a)==0;actual=verify_point_profile(source['Q'],source['Pf'],9,a,p,4);assert actual==rec['profile'];assert actual['dimensions']==[1,9,30,47,24];finite_reports.append({'factor_coefficients':list(key),'prime':p,'root':a,'ranks':[r['rank']for r in actual['degree_minors']],'formal_minor_row_labels_verified':True});print('PASS_POSITIVE_NESTED_MINORS_FOR_ALL_CHARZERO_CONJUGATES',list(key),time.monotonic()-st,flush=True)
assert not remaining and len(finite_reports)==21
fixed_records=read_data('fixed_rank_records');directories={}
for value,name in [(1,'one'),(-1,'minus_one'),(3,'three')]:
 folder=(ROOT/inp['fixed_'+name+'_d2']).parent
 for d in [2,3,4]:assert folder/('d'+str(d)+'_coordinates.json.gz')==ROOT/inp['fixed_'+name+'_d'+str(d)]
 directories[str(value)]=folder
fixed=verify_fixed_quotients(source,directories,fixed_records)
report={'status':'PASS_ALLCLOSED_DIAGONAL_COMMUTATIVE_PARAMETER_QUOTIENT_THROUGH_DEGREE_FOUR','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'generic_dimensions':[1,9,30,47,24],'closed_special_dimensions':{str(r['n']):r['dimensions']for r in fixed['fibers']},'two_basis_unit_domain_reports':unit_reports,'two_basis_cover':cover,'finite_positive_nested_minor_certificates':finite_reports,'fixed_QQ_certificates':fixed,'formal_local_Cramer_lift_and_PID_freeness_proof_required':True,'finite_free_over_QQ_n_inverting_n_squared_minus_one_and_n_minus_three_in_degrees_0_to_4':True,'flatness_in_all_degrees_asserted':False,'original_nonc_algebra_Hilbert_series_asserted':False,'closed_original_candidate_exhaustion_asserted':False,'AS_sufficiency_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
