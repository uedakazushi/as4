"""Fresh elliptic candidate and all-closed norm-product-open finite Koszul proof."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_third_degree2_Koszul import verify_third_uniform
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for item in inp['parents']:assert json.loads((ROOT/item['certificate']).read_text())['status']==item['status']
 with gzip.open(ROOT/inp['literal_coefficients'],'rt')as f:literals=json.load(f)
 reference=json.loads((ROOT/inp['filtration_reference']).read_text());r=verify_third_uniform(ROOT,literals,reference);assert r['positive_full32_norm_witnesses']['minor_count']==59 and r['all11_colon_dimension_vectors_match']
 report={'status':'PASS_RESONANT_THIRD_ELLIPTIC_ALL_CLOSED_AS_ON_EXPLICIT_NORM_PRODUCT_OPEN','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_elliptic_candidate_degree2_filtration_and_units':r,'all_closed_D_nonzero_Koszul_AS':True,'both_sqrt2_choices_both_scalar_Nakayama_signs_and_all_geometric_branches':True,'D_finite_determinant_norm_product_defined_by_pinned_coefficients_and_indices':True,'D_expanded_or_factored':False,'all_remaining_D_roots_AS_classified':False,'all_closed_original_candidate_exhaustion':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
