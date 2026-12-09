"""All closed members of the explicit primitive fixed family: full classes and Aut."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_fzero_closed_isomorphism import verify_closed_isomorphism
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_fzero_all_closed_isomorphism_and_Aut'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 parent=json.loads((ROOT/inp['all_closed_AS_parent_certificate']).read_text());assert parent['status']=='PASS_ALLCLOSED_RESONANT_CURVE_AS_EXISTS_IFF_XY_NOT17'and parent['explicit_primitive_fzero_family_all_Punit_closed_points_Koszul_AS'];atlas=json.loads((ROOT/inp['normalizer_certificate']).read_text());assert atlas['status']=='PASS'and atlas['full_normalizer']
 action=verify_closed_isomorphism(ROOT);assert action['actual_J_both256_tensor_identities_verified']and action['opposite_r_families_disjoint_at_all_closed_parameters_proof_identities_verified']
 report={'status':'PASS_EXPLICIT_RESONANT_FZERO_AS_FAMILY_ALL_CLOSED_FULL_ISOMORPHISM_AND_AUT','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_actual_whole_tensor_actions_and_nonintersection':action,'fixed_r_class_parameter':'u=h^3 in k* minus {delta,delta^2}','fixed_r_all_closed_isomorphism_iff':'uprime=u','both_r_choices_isomorphism_iff':'(rprime,uprime)=(r,u) or (-r,1/u)','all_closed_family_members_full_graded_Aut':'Gm x mu2','opposite_Nakayama_signs_nonisomorphic':True,'all_closed_original_candidate_exhaustion':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
