"""Original source-bound characteristic-zero two-coordinate cover on Gamma."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Szero_coefficient_restriction import verify_Szero_coefficient_restriction
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_coefficient_restriction'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['identity_literals'],'rt')as f:literal=json.load(f)
 result=verify_Szero_coefficient_restriction(ROOT,literal)
 out={'status':'PASS_RESONANT_ORIGINAL_SZERO_PUNIT_XY17_OR33_AND_AS_ONLY_SIX_XY33_POINTS',
  'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_source_and_QQ_quintic_identity':result,
  'all_closed_Szero_Punit_candidates_satisfy_xy17_or33':True,
  'Szero_AS_candidates_only_six_distinct_xy33_coefficient_pairs':True,
  'both_Nakayama_signs':True,'parameter_denominators_introduced':False,
  'exhaustion_within_the_two_charts_AS_sufficiency_and_fullAS4':False,
  'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
