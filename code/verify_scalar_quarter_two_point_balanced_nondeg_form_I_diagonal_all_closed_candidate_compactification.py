"""Allclosed good charts and exact source-unit certificates for finite candidate compactification."""
from pathlib import Path
import gzip,hashlib,json,sys,time
import sympy as S
from flint import fmpq,nmod_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_boundary_matrix import fresh_boundary_columns,monomial_rows,modular_boundary_minor
from full_monomial_unit_certificate import verify_full_monomial_units
from diagonal_two_basis_cover import verify_two_basis_cover
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_candidate_compactification';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
def read(key):
 p=ROOT/inp[key];return json.loads(gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_text())
parameter=read('parameter_certificate');assert parameter['status']=='PASS_ALLCLOSED_DIAGONAL_COMMUTATIVE_PARAMETER_QUOTIENT_THROUGH_DEGREE_FOUR';assert parameter['generic_dimensions']==[1,9,30,47,24]and parameter['finite_free_over_QQ_n_inverting_n_squared_minus_one_and_n_minus_three_in_degrees_0_to_4']
generic=read('generic_certificate');assert generic['status']=='PASS_GENERIC_DIAGONAL_ORIGINAL_TWELVE_REDUCED_KOSZUL_AS_THREE_CLASSES';assert generic['Pzero_length12_from_flat_limit_of_generic_plane']and generic['total_threeL_model_length_upper_bound']==24 and generic['generic_original_Punit_scheme_length']==12
linear=read('linear_certificate');assert linear['status']=='PASS_ALLCLOSED_DIAGONAL_AND_XCUBE_YCUBE_ORIGINAL_PUNIT_THREE_LINEAR_NECESSITIES'
inventories=[read('inventory_'+str(j))for j in [0,1]]
for r in inventories:r['squarefree_D_degree']=r['D_degree']
cover=verify_two_basis_cover(*inventories);expected=read('cover_certificate');assert cover['E_coefficients']==expected['E_coefficients'];assert cover['common_factor_count']==30 and cover['E_degree']==91 and cover['complement_degrees']==[8611,1958];assert cover['nonzero_modular_resultant']==542509577309726118;print('PASS_EXACT_BOUNDARY_OPEN_COVER',time.monotonic()-st,flush=True)
source=fresh_diagonal_sources(ROOT);unit_reports=[]
for j,permutation in [(0,None),(1,[4,0,7,2,5,1,6,3])]:
 cols=fresh_boundary_columns(source,permutation);r=verify_full_monomial_units(cols,monomial_rows(),ROOT/inp['pivots_'+str(j)],inventories[j]['factors']);assert r['pivots']==330;unit_reports.append(r);print('PASS_FRESH_RAW_FULL_BOUNDARY_MODULE',j,time.monotonic()-st,flush=True)
finite=read('finite_good_charts');assert finite['unresolved']==[]and len(finite['records'])==30;remaining={tuple(r['coefficients'])for r in cover['common_factors']};critical={('-1','1'),('1','1'),('-3','1')};finite_reports=[];nn=S.Symbol('n')
for rec in finite['records']:
 key=tuple(rec['factor_coefficients']);assert key in remaining;remaining.remove(key);g=S.Poly.from_list([S.Rational(c)for c in reversed(key)],nn);assert g.is_irreducible
 if key in critical:assert rec['status']=='EXCLUDED_THREE_KNOWN_MODEL_STRATA';continue
 p=rec['prime'];a=rec['root'];assert S.isprime(p);cs=[]
 for c in key:
  z=fmpq(c);assert int(z.denominator)%p;cs.append(int(z.numerator)*pow(int(z.denominator),-1,p)%p)
 gg=nmod_poly(cs,p);assert gg.degree()==g.degree()and gg(a)==0;linear=rec['linear'];assert len(linear)==8 and all(isinstance(c,int)for c in linear);actual=modular_boundary_minor(source,linear,p,a,rec['minor']['selected_sources']);assert actual==rec['minor']and actual['rank_GF']==330 and actual['minor_determinant'];finite_reports.append({'factor_coefficients':list(key),'prime':p,'root':a,'hyperplane_coefficients':linear,'full_monomial_minor_order':330,'minor_determinant':actual['minor_determinant']});print('PASS_FULL330_GOOD_CHART_ALL_CHARZERO_CONJUGATES',g.degree(),linear,time.monotonic()-st,flush=True)
assert not remaining and len(finite_reports)==27
report={'status':'PASS_ALLCLOSED_DIAGONAL_FINITE_FLAT_CANDIDATE_COMPACTIFICATION_AND_EXHAUSTION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'two_full_boundary_unit_certificates':unit_reports,'two_basis_cover':cover,'finite_good_chart_certificates':finite_reports,'R_inverts':'(n^2-1)*(n-3)','projective_commutative_candidate_model_finite_flat_degree':24,'generic_Punit_candidate_schematic_closure_finite_flat_degree':12,'all_closed_Punit_candidate_fibers_equal_Punit_open_of_generic_closure':True,'flatclosure_torsionfree_PID_and_square_surjection_proof_required':True,'n_one_Punit_candidates_known_separately':8,'n_minus_one_and_three_original_Punit_candidates_known_empty':True,'both_scalar_Nakayama_signs':True,'all_closed_AS_sufficiency_asserted':False,'all_closed_Punit_geometric_count_twelve_asserted':False,'all_closed_isomorphism_classes_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
