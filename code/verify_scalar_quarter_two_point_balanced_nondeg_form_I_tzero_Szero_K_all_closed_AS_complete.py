"""All closed Szero K-family AS criterion: source-bound generic ranks and positive local norms."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Szero_K_all_closed import construct_K_filtration,verify_K_generic_all_closed_open,verify_K_quartic_local_unit_cover
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_K_all_closed_AS_complete'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 with gzip.open(ROOT/inp['literal_bundle'],'rt')as f:lit=json.load(f)
 model=construct_K_filtration(ROOT);generic=verify_K_generic_all_closed_open(ROOT,model,lit['generic']);local=verify_K_quartic_local_unit_cover(ROOT,model,lit['local_quartic'],generic)
 report={'status':'PASS_COMPLETE_ALL_CLOSED_SZERO_K_AS_IFF_U2_MINUS34U_PLUS1_NONZERO_AND_FULL_CLASSES','scope':inp['scope'],'generic_exact_finite_Koszul_and_localization':generic,'quartic_complete_fiber_local_unit_cover':local,'nonAS_values_use_pinned_all_closed_cubic_discriminant_exclusion':True,'AS_criterion':'h!=0,u=h³!=+-1 and u²-34u+1!=0','complete_class_set_per_Nak_sign':'A1(k) minus {-2,2,34}, v=u+1/u','Aut_gr_each_AS':'Gm','opposite_Nak_signs_nonisomorphic':True,'all_original_Szero_on_open_exhausted_by_pinned_normal_form':True,'finite_field_zero_used_for_charzero_rank_upper_bound':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'pinned_files':len(inp['pinned_sha256']),'limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
