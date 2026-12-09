"""Full candidate scheme, actual finite Koszul filtrations and complete orbits at n=5."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_fixed_candidate_finite_algebra import verify_fixed_candidate_finite_algebra
from diagonal_fixed_candidate_finite_Koszul import verify_fixed_candidate_finite_Koszul
from diagonal_fixed_closed_orbit_maps import verify_fixed_closed_diagonal_orbit_maps
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_n_five_complete';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
def read(key):
 p=ROOT/inp[key];return json.loads(gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_text())
parent=read('compactification_certificate');assert parent['status']=='PASS_ALLCLOSED_DIAGONAL_FINITE_FLAT_CANDIDATE_COMPACTIFICATION_AND_EXHAUSTION' and parent['projective_commutative_candidate_model_finite_flat_degree']==24
source=fresh_diagonal_sources(ROOT);literal=read('finite_algebra');separator=read('separator')[0];rec=read('reduced_coordinates')[0];lits=read('filtration_literals');ref=read('filtration_table');assert rec['n']==separator['n']=='5'
finite=verify_fixed_candidate_finite_algebra(source,literal,separator,'5',8,8);AS=verify_fixed_candidate_finite_Koszul(ROOT,source,rec,lits,separator,8,ref);assert len(AS['finite_filtration_records'])==2;orbits=verify_fixed_closed_diagonal_orbit_maps(ROOT,[rec],{'5':separator},['5']);assert len(orbits)==1 and orbits[0]['isomorphism_classes']==2 and orbits[0]['fixed_points']=={'g':0,'J':0,'gJ':0}
report={'status':'PASS_COMPLETE_CLOSED_DIAGONAL_N_FIVE_EIGHT_REDUCED_KOSZUL_AS_TWO_CLASSES_AUT_GM','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_candidate_scheme':finite,'all_geometric_candidate_finite_Koszul_filtrations':AS,'full_graded_isomorphism_orbits':orbits,'whole_candidate_exhaustion_uses_pinned_finiteflat24_parent':True,'all_eight_geometric_candidates_Koszul_AS':True,'full_graded_classes_per_fixed_Nak_sign':2,'full_graded_Aut_each':'Gm','opposite_Nak_signs_not_isomorphic':True,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
