from pathlib import Path
import json,hashlib,tempfile,shutil,time
from first_I_double_cubic_kminus5_closed_exclusion import verify_kminus5_closed
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kminus5_all_closed_AS_exclusion'
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
 started=time.monotonic();path=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(path))
 for p,h in inp['pinned_sha256'].items():assert sha(ROOT/p)==h,('PIN_MISMATCH',p)
 frozen=[]
 for parent in inp['parents']:
  cert=json.load(open(ROOT/parent['certificate']));assert cert['status']==parent['status'];assert cert['input_sha256']==sha(ROOT/parent['input']);frozen.append({'id':parent['id'],'certificate_sha256':sha(ROOT/parent['certificate']),'input_sha256':sha(ROOT/parent['input']),'parent_not_rerun':True})
 holder=Path(tempfile.mkdtemp(prefix='as4-kminus5-',dir='/tmp/as4-research'));scratch=holder/'proof'
 try:
  report=verify_kminus5_closed(ROOT,inp,scratch);assert report['status']=='PASS_ALL_CLOSED_ORIGINAL_KAPPA_MINUS5_AND_RECIPROCAL_MINUS_FIFTH_PUNIT_RANK6_CANDIDATES_NON_AS';report.update(input_sha256=sha(path),pinned_files=len(inp['pinned_sha256']),frozen_parent_bindings=frozen,scope=inp['scope'],limitations=inp['limitations'],total_verifier_seconds=time.monotonic()-started)
 except BaseException:print('FAILED_SCRATCH_PRESERVED',holder,flush=True);raise
 else:shutil.rmtree(holder)
 for p,h in inp['pinned_sha256'].items():assert sha(ROOT/p)==h,('POST_PROOF_PIN_MISMATCH',p)
 assert sha(path)==report['input_sha256']
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['pinned_files'],report['total_verifier_seconds'],flush=True)
if __name__=='__main__':main()
