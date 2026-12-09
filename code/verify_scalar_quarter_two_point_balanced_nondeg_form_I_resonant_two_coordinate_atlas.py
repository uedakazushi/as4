"""Original source-bound characteristic-zero two-coordinate cover on Gamma."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Szero_V11zero_exclusion import verify_two_coordinate_atlas
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_two_coordinate_atlas'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['unit_literals'],'rt')as f:literal=json.load(f)
 result=verify_two_coordinate_atlas(ROOT,literal)
 out={'status':'PASS_RESONANT_ALL_CLOSED_ORIGINAL_PUNIT_TWO_COORDINATE_ATLAS',
  'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_source_and_QQ_unit_identity':result,
  'all_closed_resonant_original_Punit_candidates_in_Dv4_union_Dv11':True,
  'both_Nakayama_signs':True,'parameter_denominators_introduced':False,
  'exhaustion_within_the_two_charts_AS_sufficiency_and_fullAS4':False,
  'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
