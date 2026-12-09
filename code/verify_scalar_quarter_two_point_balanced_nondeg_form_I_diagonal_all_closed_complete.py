"""All closed diagonal first-I candidates: complete AS, lengths and full orbits."""
from pathlib import Path
import sys,json,gzip,hashlib,time,argparse
from flint import fmpq,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_fixed_candidate_finite_algebra import verify_fixed_candidate_finite_algebra
from diagonal_rational_candidate_Koszul_components import verify_rational_candidate_finite_Koszul_components
from diagonal_rational_closed_orbit_maps import verify_rational_closed_diagonal_orbit_maps
from diagonal_all_closed_Koszul_cover import replay_generic_branch,replay_local_cover
from diagonal_all_closed_support import verify_exception_support,verify_candidate_ramification
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_complete'

def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--reuse-pinned-cover-certificate',action='store_true');args=parser.parse_args();st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for key in inp['pinned_paths']:assert sha(ROOT/inp[key])==inp[key+'_sha256'],('PIN_MISMATCH',key)
 def read(key):
  p=ROOT/inp[key];return json.loads(gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_text())
 parents=[]
 for item in inp['parents']:
  r=read(item['certificate_key']);assert r['status']==item['required_status'];parents.append({'certificate':inp[item['certificate_key']],'status':r['status']})
 ref=read('filtration_table');records=read('generic_literals');local=read('local_cover_literals');assert len(records)==2 and len(local)==21
 if args.reuse_pinned_cover_certificate:
  bound=read('completed_cover_certificate');assert bound['status']=='PASS_BOUND_COMPLETED_GENERIC_DIAGONAL_BOTH_BRANCHES_AND_ALL21_LOCAL_UNIT_NORM_COVERS'
  for path,expected in bound['replayed_code_and_literal_sha256'].items():assert sha(ROOT/path)==expected
  cover=bound['records'];mode='PINNED_COMPLETED_EXACT_GENERIC_AND_FULL_SPLIT_LOCAL_NORM_REPLAYS'
 else:
  cover=[]
  for record in records:
   generic,model=replay_generic_branch(ROOT,record,ref);ls=[replay_local_cover(ROOT,record,r,generic,model,ref) for r in local if r['branch']==record['branch']];cover.append({'generic':generic,'local_covers':ls})
  mode='FRESH_FULL_EXACT_GENERIC_AND_LOCAL_REPLAY'
 assert [len(r['local_covers']) for r in cover]==[10,11] and all(len(r['generic']['generic_finite_filtration']['basis_trace'])==154 for r in cover);support=verify_exception_support(records,local);ramification=verify_candidate_ramification(ROOT)
 source=fresh_diagonal_sources(ROOT);rec=read('minus_three_halves_reduced')[0];separator=read('minus_three_halves_separator')[0];literal=read('minus_three_halves_finite_algebra');filtrations=read('minus_three_halves_filtrations');assert {r['factor'] for r in filtrations}==set(range(1,7));finite=verify_fixed_candidate_finite_algebra(source,literal,separator,'-3/2',12,12);AS=verify_rational_candidate_finite_Koszul_components(ROOT,source,rec,filtrations,separator,12,ref);orbit=verify_rational_closed_diagonal_orbit_maps(ROOT,[rec],{'-3/2':separator},['-3/2'])[0];assert orbit['isomorphism_classes']==3 and orbit['fixed_points']=={'g':0,'J':0,'gJ':0};g=fmpq_poly(list(map(fmpq,orbit['g_map'])));a,b=fmpq(277,29),fmpq(-291,29);assert g(a)==b and rec['Gaussian_factors'][0]['degree']==rec['Gaussian_factors'][1]['degree']==1;assert fmpq_poly([fmpq(c) for c,d in rec['Gaussian_factors'][0]['coefficients']])(a)==0 and fmpq_poly([fmpq(c) for c,d in rec['Gaussian_factors'][1]['coefficients']])(b)==0 and [0,'g',True] in orbit['all_original_generator_tensor_actions_verified'];assert sum(r['degree_over_Qi'] for r in AS['finite_filtration_records'])==11
 table=[{'coefficient':'-1,3','length':0,'geometric_points':0,'classes':0,'Aut':[]},{'coefficient':'0','length':12,'geometric_points':12,'classes':1,'Aut':['Gm']},{'coefficient':'1,5/3,5','length':8,'geometric_points':8,'classes':2,'Aut':['Gm','Gm']},{'coefficient':'2n²+n−5=0','length':12,'geometric_points':8,'classes':2,'Aut':['Gm','Gm'],'local_lengths':[1]*4+[2]*4},{'coefficient':'7','length':12,'geometric_points':8,'classes':3,'Aut':['Gm_times_mu2','Gm_times_mu2','Gm'],'local_lengths':[1]*4+[2]*4},{'coefficient':'n²−2n−7=0','length':12,'geometric_points':10,'classes':3,'Aut':['Gm_times_mu2','Gm','Gm'],'local_lengths':[1]*8+[2]*2},{'coefficient':'all_other_n','length':12,'geometric_points':12,'classes':3,'Aut':['Gm','Gm','Gm']}]
 report={'status':'PASS_ALLCLOSED_DIAGONAL_FIRST_I_COMPLETE_ORIGINAL_CANDIDATE_KOSZUL_AS_LENGTHS_FULL_ISOMORPHISM_AND_AUTOMORPHISMS','input_sha256':sha(ip),'scope':inp['scope'],'completed_parent_proofs':parents,'cover_replay_mode':mode,'generic_and_local_Koszul_cover':cover,'exact_degree11_remaining_exception_support':support,'candidate_generator_recovery_and_ramification':ramification,'minus_three_halves_new_complete_fiber':{'finite_candidate_algebra':finite,'direct_eleven_point_Koszul':AS,'all_original_generator_orbits':orbit,'last_point_AS_transfer':{'source_T':'277/29','target_T':'-291/29','generator':'diag(1,-1,1,-1)','source_factor':0,'target_factor':1}},'classification_table_per_fixed_Nak_sign':table,'all_closed_original_Punit_geometric_candidates_Koszul_AS':True,'AS_existence_iff':'n not in {-1,3}','different_n_and_opposite_Nak_signs_not_isomorphic':True,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
