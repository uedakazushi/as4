"""Universal first-I cubic syzygy algebra and exact degree-three/four ranks."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_cubic_syzygy_structure import verify
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_cubic_syzygy_structure'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 literal=json.loads((ROOT/inp['literal']).read_text());result=verify(ROOT,literal);report={'status':'PASS_UNIVERSAL_FIRST_I_CUBIC_SYZYGY_STRUCTURE_AND_GENERIC_Q3_Q4_EXACT_RANKS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'replay':result,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','full_AS4_classification':False,'limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
