"""All closed Punit other-s candidates: exact exceptional field graphs and local minors."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_other_s_all_closed import verify_exception_graphs,regular_coordinates,verify_local_covers
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_all_closed_AS_classification'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for item in inp['parents']:
  assert json.loads((ROOT/item['certificate']).read_text())['status']==item['status']
 load=lambda name:json.loads((ROOT/name).read_text());uniform=load(inp['uniform_literals']);projective=load(inp['projective_literals']);literals=load(inp['local_literals']);generic=load(inp['generic_certificate'])['fresh_original_rationalized_candidate_finite_filtration_and_localization'];reference=load(inp['filtration_reference']);graphs=verify_exception_graphs(uniform,projective,literals);typed=regular_coordinates(ROOT,uniform,projective,literals);covers=verify_local_covers(typed,literals,generic,reference);assert len(covers)==8 and len(typed['fractions'])==608
 report={'status':'PASS_OTHER_S_ALL_CLOSED_PUNIT_AS_IFF_U_NOT_DELTA_SQUARED_AND_FULL_CLASSIFICATION','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'exact_E77_factor_graph_partition':graphs,'fresh_original_tensor_and_regular_normalized_point_coordinates':True,'typed_regular_coefficient_functions':len(typed['fractions']),'exact_denominator_units_on_all_eight_graphs':True,'all_eight_complete_local_covers':covers,'generic_rank_upper_bounds_source':'Pinned parent718 exact generic row reconstruction and ideal/colon identities; finite field zeros are never used for characteristic-zero upper bounds.','all_closed_Punit_other_s_AS_iff':'u != (3-2r)^2','AS_class_parameter_for_fixed_r_and_Nakayama':'u in k* minus {delta,-delta,delta^2}','full_Aut':{'u=kappa,1':'Gm x mu2','other_allowed_u':'Gm'},'opposite_r_isomorphism_iff':'uprime=1/u','opposite_scalar_Nakayama_signs_nonisomorphic':True,'exact_common_AS_classes_with_fixed_family':['u=kappa','u=1'],'Pzero_points_classified_in_other_charts':False,'all_closed_original_candidate_exhaustion':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
