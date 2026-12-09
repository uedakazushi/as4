"""Full original candidate scheme and AS proof on the generic resonant curve.

Replays original scheme-level three-linear identities, positive degree4
source minors and all three rank4 algebras including their nilpotents.
The written proof supplies the flat Pzero limit and finite-bar-complex
generic Koszul arguments from the previously proved n7 AS classification.
"""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_plane_necessity import verify_plane_necessity_on_G
from first_I_resonant_positive_bounds import verify_positive_bounds
from first_I_resonant_full_candidates import verify_full_models
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_curve_generic_complete'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 assert json.loads((ROOT/inp['plane_parent_certificate']).read_text())['status']=='PASS_UNCONDITIONAL_GENERIC_FIRST_I_T_ZERO_PLANE_CLASSIFICATION'
 assert json.loads((ROOT/inp['closed_AS_parent_certificate']).read_text())['status']=='PASS_ALLCLOSED_DIAGONAL_FIRST_I_COMPLETE_ORIGINAL_CANDIDATE_KOSZUL_AS_LENGTHS_FULL_ISOMORPHISM_AND_AUTOMORPHISMS'
 necessity=verify_plane_necessity_on_G(ROOT);assert necessity['scheme_theoretic_not_only_geometric_point_necessity'];positive=verify_positive_bounds(ROOT,json.loads((ROOT/inp['positive_minor_literal']).read_text()));assert positive['full_degree4']['positive_minor_order']==471 and positive['boundary_degree4']['positive_minor_order']==330
 models=verify_full_models(ROOT);assert models['total_rank']==12 and models['total_generic_geometric_points']==10 and models['two_double_points_dual_numbers'];assert[(r['generic_geometric_points'],r['generic_dual_number_points'])for r in models['models']]==[(3,1),(3,1),(4,0)]
 assert all(r['all15_original_necessary_quadrics_zero_in_full_nonreduced_algebra']and r['both256_original_twisted_cyclic_tensors_verified_in_full_rank4_algebra']and r['all_structure_coefficients_and12V_P_regular_at_h1']and r['P_s_A_s_discriminant_norms_nonzero_in_full_n7_fiber']for r in models['models'])
 report={'status':'PASS_GENERIC_RESONANT_CURVE_FULL_ORIGINAL_CANDIDATES_LENGTH12_GEOMETRIC10_ALL_KOSZUL_AS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_scheme_theoretic_three_linear_necessity':necessity,'fresh_positive_degree4_and_boundary_minors':positive,'fresh_full_nonreduced_rank12_candidate_models':models,'original_Punit_candidate_scheme_length':12,'original_geometric_candidates':10,'simple_geometric_points':8,'double_geometric_points':2,'each_double_local_algebra':'k[epsilon]/(epsilon^2)','all_geometric_original_candidates_Koszul_AS':True,'candidate_exhaustion_proof_method':'Positive source bounds give total length<=24; contraction over QQ[x,y]_(G) of known plane Pzero length12 gives disjoint length12 limit; explicit closed-immersed Punit rank12 models saturate the bound scheme-theoretically.','generic_AS_proof_method':'All models finite free and Punit at h1,n7; each dominant component has a known n7 AS point. Locally free apolar Frobenius family, each finite internal-degree bar complex and semicontinuity imply generic Koszul AS on every component.','full_graded_isomorphism_and_automorphism_classification_proved':False,'all_closed_curve_classification_proved':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
