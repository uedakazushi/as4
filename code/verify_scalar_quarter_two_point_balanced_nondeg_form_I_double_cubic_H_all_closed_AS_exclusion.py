"""Fresh native original H-curve proof; L and flat-six containment are proved."""
from pathlib import Path
import hashlib,json,shutil,sys,tempfile,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_double_cubic_H_closed_exclusion import verify_H_closed_exclusion
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_H_all_closed_AS_exclusion'
def main():
 started=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(ip))
 for path,h in inp['pinned_sha256'].items():
  with(ROOT/path).open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,('PIN_MISMATCH',path)
 for path,status in inp['parents'].items():assert json.load(open(ROOT/path))['status']==status
 scratch=Path(tempfile.mkdtemp(prefix='as4-original-H-closed-'));print('FRESH_ORIGINAL_H_CLOSED_SCRATCH',scratch,flush=True)
 try:report=verify_H_closed_exclusion(ROOT,inp,scratch)
 except BaseException:print('FAILED_ORIGINAL_H_CLOSED_SCRATCH_PRESERVED',scratch,flush=True);raise
 else:shutil.rmtree(scratch)
 report.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-started)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
