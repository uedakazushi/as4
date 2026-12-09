"""Exact hypotheses for the resonant quartic geometry and generic AS proof."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_resonant_quartic import verify
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_quartic_generic_AS'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 parent=json.loads((ROOT/inp['closed_AS_parent_certificate']).read_text());assert parent['status']=='PASS_ALLCLOSED_DIAGONAL_FIRST_I_COMPLETE_ORIGINAL_CANDIDATE_KOSZUL_AS_LENGTHS_FULL_ISOMORPHISM_AND_AUTOMORPHISMS'
 literal=json.loads((ROOT/inp['literal']).read_text());result=verify(ROOT,literal);assert result['positive_degree1_flattening_minor_at_regular_n7_sample']==inp['expected_support_minor']
 assert result['two_distinct_projective_candidate_points_at_same_generic_coefficient']and all(r['g_top_tensor_eigenvalues']==[-1,-1]for r in result['generic_original_candidate_and_regular_AS_sample_records'])
 report={'status':'PASS_RESONANT_COEFFICIENT_QUARTIC_GEOMETRY_AND_TWO_GENERIC_KOSZUL_AS_CANDIDATES','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_candidate_geometry_and_specialization':result,'generic_AS_proof_method':'Exact original Punit/rank6, both scalar twisted-cyclic tensors and regular specialization to known n7 Koszul AS points; locally free apolar Frobenius family, each finite internal-degree bar complex and generic semicontinuity, then Koszul Frobenius duality.','generic_projective_candidate_points_proved_Koszul_AS_at_least':2,'generic_automorphism_subgroup':'Gm x mu2','complete_generic_automorphism_groups_or_graded_isomorphism_count_proved':False,'all_closed_curve_AS_sufficiency_or_candidate_exhaustion_proved':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
