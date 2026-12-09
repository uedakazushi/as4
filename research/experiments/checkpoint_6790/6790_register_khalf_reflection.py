from pathlib import Path
from zoneinfo import ZoneInfo
import json,hashlib,datetime,gzip,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_reflection_transport';ip=Path('research_inputs/'+slug+'.json');cp=Path('certificates/'+slug+'_certificate.json');data=json.loads(ip.read_text());cert=json.loads(cp.read_text())
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert cert['status']=='PASS_ALL_CLOSED_KAPPA_HALF_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS_BY_GLOBAL_GENERATOR_REFLECTION'and cert['input_sha256']==sha(ip)and cert['pinned_files']==821
for p,h in data['pinned_sha256'].items():assert sha(p)==h,('PIN_CHANGED',p)
qa=json.load(open('work/6789_khalf_reflection_PDF_QA.json'));assert[d['pages']for d in qa]==[51,1389,1386]and[d['overfull_hboxes']for d in qa]==[0,3,3]
for d in qa:assert d['references_stable']and d['author_blank']and sha(d['document']+'.pdf')==d['pdf_sha256']
visual=dict(status='PASS_ACTUALLY_VIEWED_ALL_NEW_KHALF_REFLECTION_PROOF_AND_ADJACENT_PAGES_IN_BOTH_DOCUMENTS_AND_PLAN',notes_pages=[1304,1305,1306,1307],paper_pages=[1305,1306,1307,1308],plan_pages=[50,51],pdf_sha256={d['document']:d['pdf_sha256']for d in qa},author_blank=True,mathematical_displays_and_new_section_transitions_visible=True)
Path('work/6789_khalf_reflection_visual_QA.json').write_text(json.dumps(visual,indent=2)+'\n')
dest=Path('research/experiments/checkpoint_6790');dest.mkdir(exist_ok=True)
claims=json.load(open('research/CLAIMS.json'));assert len(claims['claims'])==786
parent='C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-I-DOUBLE-CUBIC-KTWO-ALL-CLOSED-AS-EXCLUSION';reflection='C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-I-DOUBLE-CUBIC-H-ALL-CLOSED-AS-EXCLUSION';assert{parent,reflection}<={d['id']for d in claims['claims']}
claims['updated_date']=datetime.datetime.now(ZoneInfo('Asia/Tokyo')).date().isoformat()
claims['claims'].append(dict(id='C-'+slug.upper().replace('_','-'),title='固定二重根係数κ1/2の元候補を実生成元反射で全閉AS排除',statement=data['scope']+' Frozen parent783 with814pins is read and bound, not rerun or overwritten. Global generator reversal before any curve restriction freshly checks all192actualframe entries, all144JswapJ entries, all144Ccongruence entries, determinants1, direct selected first-six Pfaffian preservation, and actual nonselected C(6,7) zero-based plusone negative with every source unchanged. r->1/r exchanges original x,y; kappa*(kappa^-1-2)=-(2*kappa-1); tau andT unchanged, includingT0; allroots andbothscalar Nakayama signs. No original L or flat-six containment assumed. Native821pin PASS '+str(cert['seconds'])+'sec. Main three PDFs51/1389/1386 rebuilt, refs stable, blank authors, overfull0/3/3; all new proof plus adjacent pages in BOTH notes/paper and plan actually viewed. NewASunits k-2 and2*k-1 may be added only under hypothetical AS in this same chart. Full plane, Pzero charts, global L/B necessities, full AS4,audit,novelty OPEN.',proof_status='proof_written',audit_status='pending',computation_status='passed',novelty_status='unsearched',dependencies=[parent,reflection],issues=[],evidence=[dict(path='research/proofs/'+slug.upper()+'.tex',locator='QBDKR1–5; allclosed kappa1/2, T0 included, exact original selected chart'),dict(path='code/verify_'+slug+'.py',locator='isolated actual generator transport, real nonselected-C negative, frozen parent binding'),dict(path=str(ip),locator='821 frozen pins including complete814pin parent closure and parent certificate'),dict(path=str(cp),locator=cert['status']),dict(path=str(dest/'6789_khalf_reflection_PDF_QA.json'),locator='main PDFs51/1389/1386; stable refs; blank authors; overfull baseline0/3/3'),dict(path=str(dest/'6789_khalf_reflection_visual_QA.json'),locator='all new proof and adjacent pages in both documents, final plan pages actually viewed')],limitations=data['limitations']))
Path('research/CLAIMS.json').write_text(json.dumps(claims,ensure_ascii=False,indent=2)+'\n')
s=json.load(open('research/STATE.json'));task=next(t for t in s['tasks']if t['id']==s['next_task_id'])
for p in ['research/proofs/'+slug.upper()+'.tex','code/verify_'+slug+'.py',str(ip),str(cp)]:
 if p not in task['progress_artifacts']:task['progress_artifacts'].append(p)
Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for number in range(6781,6791):
 for p in Path('work').glob(str(number)+'_*'):
  if not p.is_file()or p.name.endswith('.bin.gz')or p.suffix not in['.py','.cpp','.hpp','.json','.txt','.gz']or p.stat().st_size>20000000:continue
  target=dest/p.name
  if p.stat().st_size>100000 and p.suffix!='.gz':
   with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
  else:shutil.copy2(p,target)
print('REGISTERED_FORMAL787_KHALF_ALL_CLOSED_ORIGINAL_SELECTED_CHART_EXCLUSION',cert['seconds'],cert['pinned_files'],'PDFpages',[d['pages']for d in qa],flush=True)
