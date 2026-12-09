"""Fresh characteristic-zero Sunit necessity and explicitly conditional reductions."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Sunit_marked_root_necessity import verify_DHC_necessity,verify_AD_conditional_cubic,verify_conditional_odd_recovery,verify_conditional_Laurent_quadric
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Sunit_marked_root_necessity'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['reduction_literals'],'rt')as f:literal=json.load(f)
 a=verify_DHC_necessity(ROOT,literal['DHC']);b=verify_AD_conditional_cubic(ROOT,literal['AD_cubic']);c=verify_conditional_odd_recovery(ROOT);d=verify_conditional_Laurent_quadric(ROOT)
 out={'status':'PASS_RESONANT_SUNIT_UNCONDITIONAL_DHC_AND_EXPLICITLY_CONDITIONAL_MARKED_ROOT_LAURENT_REDUCTION',
  'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],
  'unconditional_D_equals_minus_HC':a,'AD_conditional_cubic':b,'AD_cubic_conditional_odd_recovery':c,'conditional_Laurent_quadric':d,
  'global_A_relation_proved':False,'both_Nakayama_signs':True,'full_Sunit_exhaustion_or_full_AS4':False,
  'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
