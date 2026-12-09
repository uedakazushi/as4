"""Source-bound all-closed original Szero geometric candidate normal form."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Szero_open_normal_form import verify_Szero_open_normal_form
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_open_normal_form'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');d=json.loads(ip.read_text())
 for p,h in d['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in d['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 with gzip.open(ROOT/d['literal_bundle'],'rt')as f:literal=json.load(f)
 out=verify_Szero_open_normal_form(ROOT,literal);out.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),scope=d['scope'],limitations=d['limitations'],pinned_files=len(d['pinned_sha256']),seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
