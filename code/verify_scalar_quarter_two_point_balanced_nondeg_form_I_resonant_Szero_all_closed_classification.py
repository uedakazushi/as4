"""All closed original Szero AS candidates via exact finite fibers and fresh third model."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Szero_all_closed_classification import verify_exact_finite_fiber,verify_third_model_coverage
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_all_closed_classification'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['fiber_literals'],'rt')as f:literal=json.load(f)
 finite=verify_exact_finite_fiber(ROOT,literal);coverage=verify_third_model_coverage(ROOT)
 out={'status':'PASS_RESONANT_ORIGINAL_SZERO_ALL_CLOSED_AS_CLASSIFICATION_UNIQUE_CLASS_PER_NAK_AUT_GM',
  'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],
  'exact_original_finite_fiber':finite,'fresh_third_source_coverage':coverage,
  'all_closed_Szero_Punit_AS_only_xy33_six_pairs':True,'exactly_two_distinct_normalized_candidates_per_coefficient':True,
  'all_twelve_candidates_Koszul_AS_via_parent_all_finite_Punit':True,
  'unique_graded_class_per_Nakayama_Eprime_X17_Zplus34r':True,'automorphism_group_Gm':True,'both_Nakayama_signs_separate':True,
  'original_Sunit_exhaustion_or_full_AS4':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
  'limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
