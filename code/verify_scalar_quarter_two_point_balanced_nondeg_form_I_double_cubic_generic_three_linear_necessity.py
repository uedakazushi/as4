"""Source-bound geometric generic double-root first-I linear necessity."""
from pathlib import Path
import sys,json,argparse,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_double_cubic_generic_necessity import verify_generic_double_necessity,sha
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity'
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--reuse-pinned-row-certificate',action='store_true');parser.add_argument('--work-dir',type=Path,default=ROOT/'work/double_generic_necessity_exact_replay');parser.add_argument('--threads',type=int,default=3);args=parser.parse_args();assert 1<=args.threads<=4;st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(ip))
 for p,h in inp['pinned_sha256'].items():assert sha(ROOT/p)==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.load(open(ROOT/p))['status']==status
 report=verify_generic_double_necessity(ROOT,inp,args.work_dir.resolve(),args.reuse_pinned_row_certificate,args.threads);report.update(input_sha256=sha(ip),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-st);(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
