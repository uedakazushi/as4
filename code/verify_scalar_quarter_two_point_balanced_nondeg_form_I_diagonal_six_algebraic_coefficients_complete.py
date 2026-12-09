"""Whole original candidate schemes, Koszul AS sufficiency and full orbits at six algebraic diagonal coefficients."""
from pathlib import Path
import json,gzip,sys,hashlib,time
import sympy as S
from flint import fmpq,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_quadratic_coefficient_finite_algebra import verify_quadratic_coefficient_finite_algebra
from diagonal_parameterized_candidate_Koszul import verify_parameterized_candidate_Koszul
from diagonal_quadratic_coefficient_orbit_maps import verify_quadratic_coefficient_orbit_maps
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_six_algebraic_coefficients_complete';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
def read(key):
 p=ROOT/inp[key];return json.loads(gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_text())
parent=read('compactification_certificate');assert parent['status']=='PASS_ALLCLOSED_DIAGONAL_FINITE_FLAT_CANDIDATE_COMPACTIFICATION_AND_EXHAUSTION' and parent['projective_commutative_candidate_model_finite_flat_degree']==24
source=fresh_diagonal_sources(ROOT);records=read('reduced_coordinates');literals=read('filtration_literals');ref=read('filtration_table');out=[];T=fmpq_poly([0,1]);symbol=S.Symbol('T')
for case in inp['cases']:
 label=case['label'];rec=next(r for r in records if r['label']==label);lit=read(case['finite_algebra_key']);expected_geom=case['geometric_candidates'];finite,algebra=verify_quadratic_coefficient_finite_algebra(source,lit,12,expected_geom,return_algebra=True);assert rec['coefficient_minimal_polynomial']==lit['coefficient_minimal_polynomial']
 E=algebra['Punit'];L=rec['separating_shift']*E
 for c,B in zip(rec['separating_weights_n_and_W8'],[algebra['n_scalar']]+algebra['M']):L=L+c*(E*B)
 cp=L.charpoly();zero=next(j for j,c in enumerate(cp.coeffs()) if c);assert zero==algebra['dimension']-24;unitcp=cp//T**zero;constant,factors=unitcp.factor();product=fmpq_poly([constant]);G=fmpq_poly([1]);doublepoly=fmpq_poly([1]);per_n_lengths=[];factor_records=[]
 for f,e in factors:
  assert f.degree()%2==0;sp=S.Poly(sum(S.Rational(str(c))*symbol**j for j,c in enumerate(f.coeffs())),symbol);assert sp.is_irreducible;product=product*f**e;G=G*(f/f.leading_coefficient());per_n_lengths.extend([int(e)]*(int(f.degree())//2));factor_records.append({'coefficients':list(map(str,f.coeffs())),'residue_degree_over_QQ':int(f.degree()),'local_length':int(e)})
  if e==2:doublepoly=doublepoly*(f/f.leading_coefficient())
 assert product==unitcp and list(map(str,G.coeffs()))==rec['squarefree_polynomial'] and G.degree()==2*expected_geom;expected_lengths=[1]*8+[2]*2 if label=='fzero_quadratic' else [1]*12;assert sorted(per_n_lengths)==expected_lengths
 AS=verify_parameterized_candidate_Koszul(ROOT,source,rec,literals,expected_geom,ref);orbits=verify_quadratic_coefficient_orbit_maps(ROOT,rec,lit)
 if label=='fzero_quadratic':assert G.gcd(fmpq_poly([fmpq(c) for c in orbits['g_map']])-T)==doublepoly
 out.append({'label':label,'full_original_candidate_algebra':finite,'per_closed_coefficient_geometric_local_lengths':sorted(per_n_lengths),'fresh_separating_characteristic_factors':factor_records,'all_geometric_candidate_finite_Koszul_filtrations':AS,'full_graded_orbits_and_Aut':orbits});print('PASS_COMPLETE_ALGEBRAIC_DIAGONAL_COEFFICIENT_PAIR',label,time.monotonic()-st,flush=True)
assert len(out)==3 and sum(len(r['all_geometric_candidate_finite_Koszul_filtrations']['finite_filtration_records']) for r in out)==16
report={'status':'PASS_COMPLETE_SIX_ALGEBRAIC_DIAGONAL_COEFFICIENTS_ALL_ORIGINAL_CANDIDATES_KOSZUL_AS_AND_FULL_ISOMORPHISM','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'records':out,'all_six_closed_coefficients_all_geometric_candidates_Koszul_AS':True,'per_fixed_coefficient_and_Nak_sign_full_graded_classes':3,'fzero_quadratic_Aut_classes':['Gm_times_mu2','Gm','Gm'],'other_two_quadratic_equations_Aut_each':'Gm','different_coefficients_and_opposite_Nak_signs_not_isomorphic':True,'whole_candidate_exhaustion_uses_actual_full48QQ_cyclic_algebra_and_finiteflat24_parent':True,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
