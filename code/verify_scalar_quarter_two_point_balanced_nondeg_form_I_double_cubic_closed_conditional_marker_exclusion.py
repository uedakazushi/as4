"""Fresh closed marker-plane exclusion with explicit six-frame/K assumptions."""
from pathlib import Path
import hashlib,json,shutil,sys,tempfile,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_double_cubic_closed_conditional_marker import verify_closed_conditional_marker
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_conditional_marker_exclusion'
def main():
    started=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(ip))
    for path,h in inp['pinned_sha256'].items():
        with(ROOT/path).open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,('PIN_MISMATCH',path)
    for path,status in inp['parents'].items():assert json.load(open(ROOT/path))['status']==status
    scratch=Path(tempfile.mkdtemp(prefix='as4-closed-conditional-marker-'));print('FRESH_CLOSED_MARKER_SCRATCH',scratch,flush=True)
    try:r=verify_closed_conditional_marker(ROOT,inp,scratch)
    except BaseException:print('FAILED_CLOSED_MARKER_SCRATCH_PRESERVED',scratch,flush=True);raise
    else:shutil.rmtree(scratch)
    r.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-started)
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
if __name__=='__main__':main()
