"""All closed points on the explicit D221 open of the other-s resonant cover."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_other_s_uniform_Koszul import verify_uniform_other_s
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 literals=json.loads((ROOT/inp['point_localization_literals']).read_text());r=verify_uniform_other_s(ROOT,literals);assert r['localization_D_degree']==221 and r['inner_full_nonzero_norms']==189 and r['canonical_apolar_coordinates_rank_independence_verified_separately']
 report={'status':'PASS_RESONANT_OTHER_S_EXPLICIT_D221_OPEN_ALL_CLOSED_KOSZUL_AS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_rationalized_candidate_finite_filtration_and_localization':r,'all_closed_D_nonzero_Koszul_AS':True,'D_squarefree_degree':221,'both_sqrt2_choices_and_both_scalar_Nakayama_signs':True,'auxiliary_elliptic_curve_j':1728,'excluded_roots_classified':False,'all_closed_original_candidate_exhaustion':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
