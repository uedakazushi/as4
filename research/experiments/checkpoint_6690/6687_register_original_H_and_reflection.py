from pathlib import Path
from zoneinfo import ZoneInfo
import datetime,gzip,hashlib,json,shutil
base='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_H_all_closed_AS_exclusion';ref='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_H_reflection_transport';dest=Path('research/experiments/checkpoint_6687');dest.mkdir(exist_ok=True)
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
inp=json.load(open('research_inputs/'+base+'.json'));cert=json.load(open('certificates/'+base+'_certificate.json'));ri=json.load(open('research_inputs/'+ref+'.json'));rc=json.load(open('certificates/'+ref+'_certificate.json'))
assert cert['status']=='PASS_ALL_CLOSED_ORIGINAL_H_CURVE_PUNIT_RANK6_CANDIDATES_NON_AS_WITHOUT_L_OR_FLAT_SIX_ASSUMPTIONS'and cert['pinned_files']==914
assert rc['status']=='PASS_ORIGINAL_ALL_CLOSED_H_AND_REFLECTED_H_CURVES_NON_AS_BY_GLOBAL_GENERATOR_REFLECTION'and rc['pinned_files']==918
for slug,data,c in [(base,inp,cert),(ref,ri,rc)]:
 assert c['input_sha256']==sha('research_inputs/'+slug+'.json')
 for p,h in data['pinned_sha256'].items():assert sha(p)==h,('FROZEN_PIN_CHANGED',p)
assert len(cert['all_ten_serial_source_bound_exact_unit_prefix_replays'])==10 and sum(r['unit_pivots']for r in cert['all_ten_serial_source_bound_exact_unit_prefix_replays'])==2200
assert len(cert['all_ten_actual_source_all_word_integer_positive_frames'])==len(cert['all_ten_real_nonminor_plus_one_same_witness_negatives'])==10
qa=json.load(open('work/6682_H_curves_PDF_QA.json'));visual=json.load(open('work/6682_H_curves_visual_QA.json'));assert visual['status'].startswith('PASS_ACTUALLY_VIEWED_ALL_NEW_H_AND_REFLECTION')
for d in qa:assert d['references_stable']and d['author_blank']and d['pdf_sha256']==sha(d['document']+'.pdf')==visual['pdf_sha256'][d['document']]
assert[d['overfull_hboxes']for d in qa]==[0,3,3]
claimpath=Path('research/CLAIMS.json');claims=json.load(open(claimpath));assert len(claims['claims'])==785;deps=['C-'+Path(p).stem.removesuffix('_certificate').upper().replace('_','-')for p in inp['parents']];assert set(deps)<={c['id']for c in claims['claims']}
claims['updated_date']=datetime.datetime.now(ZoneInfo('Asia/Tokyo')).date().isoformat()
claims['claims'].append({'id':'C-'+base.upper().replace('_','-'),'title':'追加階数低下曲線と反射曲線の元候補を一次式・六表示仮定なしで全閉AS排除','statement':ri['scope']+' Original globalN is rebuilt as the full cyclic kernel at ALL x,y,t by54QQconstantpivots, all66x12 components/freeI12. All228 C phases, Q15, Pf495, original L phases, nine-kernel det32k^3 and B fullflat6 unitpivots are checked fresh. Ten SERIAL prescribed prefixes with2200pivots match ALL residualbytes and ALL targetunit multipliers. OriginalL:279actualsources/all470rows three-targetZZ identities, actualDdegrees83/83/81 joint84, coprime to old767 restricted unknown155; twooldchartpoints k−2/−1/2 use508/655actualsources/all714/864rows QQinteger proofs. PB:three208actualsource/all237row3targetZZframes actualjointDdegrees153/161/123, remaining (k+2)(k−7)(5k43)(2k1)^3 handled byfour208source/all237row3targetQQinteger proofs. Alltenactualnonminorplusone controls rejected usingSAMEpositivewitness/allsourcebytesunchanged. Sourcecontentremoval onlyQQ/k/tau and justifiedclosedcurveunits; no A-rankdrop inversion. Parent785fullyrebuilt/reverified. '+str(cert['seconds'])+'s/914pins fresh PASS. Actual generator reversal transports ALL192frame and ALL144C components, JswapJ all144, direct selectedPf fixed; kappaH(kappa^-1)=Href and kappa^4S(kappa^-1)=-S, two curves disjointonS. Independentreflectionfresh'+str(rc['seconds'])+'s/918pins plus actualnonselectedC(6,7)+1 negativePASS. ThreePDFs51/1388/1385 matching and allnewproof+adjacentpagesinBOTHnotes/paper andplanactuallyviewed. Fullcoefficientplane/otherPzero/fullAS4/audit/novelty OPEN.','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],'evidence':[{'path':'research/proofs/'+base.upper()+'.tex','locator':'QBDH1–15; originalH theorem and actual-reflection corollary; no L/flat-six assumptions'},{'path':'code/first_I_double_cubic_H_closed_exclusion.py','locator':'fresh original kernel/source, ten serial exact prefixes, ten all-row integer frames and ten same-witness actual negatives, closed domains'},{'path':'code/verify_'+base+'.py','locator':str(cert['seconds'])+'s isolated fresh verification, 914 frozen pins'},{'path':'research_inputs/'+base+'.json','locator':'all source/pivot/literal/matrix bindings'},{'path':'certificates/'+base+'_certificate.json','locator':cert['status']},{'path':'code/verify_'+ref+'.py','locator':'actual original generator-frame and C congruence; original nonselected-C-component negative'},{'path':'research_inputs/'+ref+'.json','locator':'918 frozen pins including completed original H theorem'},{'path':'certificates/'+ref+'_certificate.json','locator':rc['status']},{'path':str(dest/'6682_H_curves_PDF_QA.json'),'locator':'three matching PDFs51/1388/1385, stable refs, blank authors and overfull baseline0/3/3'},{'path':str(dest/'6682_H_curves_visual_QA.json'),'locator':'all new proof and adjacent pages in notes AND paper plus final plan actually viewed'}],'limitations':ri['limitations']})
claimpath.write_text(json.dumps(claims,ensure_ascii=False,indent=2)+'\n')
s=json.load(open('research/STATE.json'))
task=next(t for t in s['tasks']if t['id']==s['next_task_id'])
for p in ['research/proofs/'+base.upper()+'.tex','code/first_I_double_cubic_H_closed_exclusion.py','code/verify_'+base+'.py','research_inputs/'+base+'.json','certificates/'+base+'_certificate.json','code/verify_'+ref+'.py','research_inputs/'+ref+'.json','certificates/'+ref+'_certificate.json']:
 if p not in task['progress_artifacts']:task['progress_artifacts'].append(p)
Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for number in range(6680,6688):
 for p in Path('work').glob(str(number)+'_*'):
  if not p.is_file()or p.suffix not in['.py','.cpp','.json','.txt','.gz']:continue
  target=dest/p.name
  if p.stat().st_size>100000 and p.suffix!='.gz':
   with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
  else:shutil.copy2(p,target)
shutil.copy2('work/6678_original_H_closed_native_verification.txt',dest/'6678_original_H_closed_native_verification.txt')
print('REGISTERED_FORMAL786_ORIGINAL_H_AND_REFLECTION_ALL_CLOSED_EXCLUSION',cert['seconds'],cert['pinned_files'],rc['seconds'],rc['pinned_files'],'PDFpages',[d['pages']for d in qa],flush=True)
