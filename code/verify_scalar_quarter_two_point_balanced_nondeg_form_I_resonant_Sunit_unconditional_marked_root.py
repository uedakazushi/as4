"""Unconditional marked-root necessity from the exact correct three-Q residual."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Sunit_unconditional_marked_root import verify_unconditional_marked_root
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Sunit_unconditional_marked_root'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['reduction_literals'],'rt')as f:literal=json.load(f)
 result=verify_unconditional_marked_root(ROOT,literal)
 out={'status':'PASS_RESONANT_SUNIT_ALL_CLOSED_UNCONDITIONAL_MARKED_ROOT_AND_LAURENT_COORDINATE_NECESSITY',
 'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_reconstruction_and_all_exact_identities':result,
 'global_A_and_cubic_necessary':True,'all_closed_xy_not1_or17_Laurent_coordinate_necessity':True,
 'w_v11_may_vanish':True,'both_Nakayama_signs':True,'all_residual_Pfaffian_exhaustion_AS_sufficiency_and_full_AS4':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
