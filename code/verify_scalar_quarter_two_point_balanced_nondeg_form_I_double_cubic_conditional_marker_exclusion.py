"""Exact generic conditional marker reduction; no original necessity claim."""
from pathlib import Path
import hashlib,json,sys,tempfile,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_double_cubic_conditional_marker_exclusion import verify_conditional_marker_exclusion
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion'
def main():
    start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(ip))
    for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
    for p,status in inp['parents'].items():assert json.load(open(ROOT/p))['status']==status
    with tempfile.TemporaryDirectory(prefix='as4-conditional-marker-')as folder:
        report=verify_conditional_marker_exclusion(ROOT,inp,Path(folder))
    report.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-start)
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
