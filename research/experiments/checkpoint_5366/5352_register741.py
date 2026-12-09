from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_K_generic_AS_and_isomorphism';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_open_normal_form';seed='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_n_five_complete'
old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy();sd=json.load(open('research_inputs/'+seed+'.json'))
for key in sd['pinned_paths']:
 p=sd[key];pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
for s in [parent,seed]:
 for p in ['research_inputs/'+s+'.json','certificates/'+s+'_certificate.json','research/proofs/'+s.upper()+'.tex','code/verify_'+s+'.py']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
for p in ['code/first_I_tzero_Szero_K_geometry.py','research/proofs/'+slug.upper()+'.tex']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
parents={'certificates/'+s+'_certificate.json':json.load(open('certificates/'+s+'_certificate.json'))['status']for s in [parent,seed]}
d={'schema_version':1,'scope':'Szero K-family geometric generic AS regularity from certified closed n5 AS seed and local apolar/free bar argument; rational quartic normalization; complete graded isomorphism and automorphisms WITHIN THE AS SUBSET at all model parameters. No all-closed AS sufficiency or full AS4 classification.','pinned_sha256':pins,'parents':parents,'limitations':['Generic AS only; no common finite open for infinitely many Tor vanishings asserted.','All-closed isomorphism theorem is conditional on both members being AS regular; the AS parameter subset is not fully determined.','Geometric candidate points only; no reduced candidate scheme or moduli scheme claim.','Cross-family duplicates and full AS4 classification remain open; audit pending and novelty unsearched.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Source-bound geometric generic AS proof ingredients and full within-AS-family orbits."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Szero_K_geometry import (build_Szero_K_tensors,verify_Szero_K_seed,verify_Szero_K_actions,verify_Szero_K_flattenings,verify_Szero_K_normalization)
from first_I_tzero_Szero_open_normal_form import verify_Szero_open_normal_form
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');d=json.loads(ip.read_text())
 for p,h in d['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in d['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 old='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_open_normal_form'
 with gzip.open(ROOT/'research_inputs'/(old+'_literals.json.gz'),'rt')as f:lit=json.load(f)
 necessary=verify_Szero_open_normal_form(ROOT,lit);model=build_Szero_K_tensors(ROOT)
 report={'status':'PASS_SZERO_K_GEOMETRIC_GENERIC_KOSZUL_AS_NORMALIZATION_AND_COMPLETE_WITHIN_AS_FAMILY_ISOMORPHISMS','scope':d['scope'],'original_necessary_and_converse':necessary,'closed_AS_seed':verify_Szero_K_seed(ROOT),'local_free_apolar_seed_minors':verify_Szero_K_flattenings(model),'actual_all_parameter_tensor_actions':verify_Szero_K_actions(ROOT,model),'coefficient_normalization':verify_Szero_K_normalization(),'generic_AS_uses_written_local_quadratic_and_degreewise_bar_proof':True,'complete_invariant_for_AS_members':'u+1/u','Aut_gr_for_AS_members':'Gm','both_Nak_signs_distinct':True,'all_closed_AS_sufficiency':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','limitations':d['limitations'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'pinned_files':len(d['pinned_sha256']),'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
''')
print('INPUT741_READY',len(pins))
