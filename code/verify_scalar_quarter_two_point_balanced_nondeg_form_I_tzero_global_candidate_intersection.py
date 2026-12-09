"""Source-bound global two-conic geometric candidate model and the existing K-family boundary."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_global_candidate_intersection import verify_global_candidate_intersection
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_global_candidate_intersection'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 report=verify_global_candidate_intersection(ROOT);report.update(scope=inp['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
