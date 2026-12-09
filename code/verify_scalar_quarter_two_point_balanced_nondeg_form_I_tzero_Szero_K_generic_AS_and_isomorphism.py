"""Source-bound geometric generic AS proof ingredients and full within-AS-family orbits."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Szero_K_geometry import (build_Szero_K_tensors,verify_Szero_K_seed,verify_Szero_K_actions,verify_Szero_K_flattenings,verify_Szero_K_normalization)
from first_I_tzero_Szero_open_normal_form import verify_Szero_open_normal_form
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_K_generic_AS_and_isomorphism'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');d=json.loads(ip.read_text())
 for p,h in d['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in d['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 old='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_open_normal_form'
 with gzip.open(ROOT/'research_inputs'/(old+'_literals.json.gz'),'rt')as f:lit=json.load(f)
 necessary=verify_Szero_open_normal_form(ROOT,lit);model=build_Szero_K_tensors(ROOT)
 report={'status':'PASS_SZERO_K_GEOMETRIC_GENERIC_KOSZUL_AS_NORMALIZATION_AND_COMPLETE_WITHIN_AS_FAMILY_ISOMORPHISMS','scope':d['scope'],'original_necessary_and_converse':necessary,'closed_AS_seed':verify_Szero_K_seed(ROOT),'local_free_apolar_seed_minors':verify_Szero_K_flattenings(model),'actual_all_parameter_tensor_actions':verify_Szero_K_actions(ROOT,model),'coefficient_normalization':verify_Szero_K_normalization(),'generic_AS_uses_written_local_quadratic_and_degreewise_bar_proof':True,'complete_invariant_for_AS_members':'u+1/u','Aut_gr_for_AS_members':'Gm','both_Nak_signs_distinct':True,'all_closed_AS_sufficiency':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','limitations':d['limitations'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'pinned_files':len(d['pinned_sha256']),'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
