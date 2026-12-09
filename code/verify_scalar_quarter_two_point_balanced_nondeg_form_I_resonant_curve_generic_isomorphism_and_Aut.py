"""Full graded classes and automorphisms at a generic fixed G projection."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_isomorphism_action import verify_isomorphism_action
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_curve_generic_isomorphism_and_Aut'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 parent=json.loads((ROOT/inp['exhaustion_parent_certificate']).read_text());assert parent['status']=='PASS_GENERIC_RESONANT_CURVE_FULL_ORIGINAL_CANDIDATES_LENGTH12_GEOMETRIC10_ALL_KOSZUL_AS'and parent['all_geometric_original_candidates_Koszul_AS']and parent['original_geometric_candidates']==10
 atlas=json.loads((ROOT/inp['normalizer_parent_certificate']).read_text());assert atlas['status']=='PASS'and atlas['full_normalizer']
 result=verify_isomorphism_action(ROOT);assert result['full_graded_classes_at_fixed_generic_projection_per_Nakayama_sign']==6 and result['classes_with_full_Aut_Gm_times_mu2']==2 and result['classes_with_full_Aut_Gm']==4 and result['finite_mu2_invariant_candidate_quotient_is_etale']
 report={'status':'PASS_GENERIC_RESONANT_CURVE_SIX_FULL_GRADED_ISOMORPHISM_CLASSES_AND_AUTOMORPHISMS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_full_nil_candidate_action_and_normalizer':result,'full_graded_classes_per_fixed_generic_projection_and_Nakayama_sign':6,'full_automorphism_groups':[{'classes':2,'group':'Gm x mu2'},{'classes':4,'group':'Gm'}],'finite_projective_stabilizer_invariant_quotient_rank':6,'finite_projective_stabilizer_invariant_quotient_etale':True,'opposite_scalar_Nakayama_signs_nonisomorphic':True,'cross_coefficient_complete_parameter_classification_proved':False,'all_closed_curve_classification_proved':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
