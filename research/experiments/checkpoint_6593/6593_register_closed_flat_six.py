from pathlib import Path
import datetime,gzip,hashlib,json,shutil

slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_flat_six_exclusion'
ip=Path('research_inputs/'+slug+'.json');inp=json.loads(ip.read_text())
cp=Path('certificates/'+slug+'_certificate.json');cert=json.loads(cp.read_text())
assert cert['status']=='PASS_FIXED_FLAT_SIX_ALL_CLOSED_BIVARIATE_BASE_GLOBAL_J_NECESSARY_AND_ORIGINAL_CANDIDATES_NON_AS'
assert cert['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()
assert cert['pinned_files']==599
for p,h in inp['pinned_sha256'].items():
    with open(p,'rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,p
qa=json.load(open('work/6591_closed_flat_six_PDF_QA.json'))
visual=json.load(open('work/6591_closed_flat_six_visual_QA.json'))
assert visual['status']=='PASS_ACTUALLY_VIEWED_ALL_NEW_CLOSED_FLAT_SIX_PROOF_AND_ADJACENT_NOTES_AND_PLAN'
for r in qa:
    assert r['references_stable']and r['author_blank']
    assert r['pdf_sha256']==hashlib.sha256(Path(r['document']+'.pdf').read_bytes()).hexdigest()
    assert visual['pdf_sha256'][r['document']]==r['pdf_sha256']
assert [r['overfull_hboxes']for r in qa]==[0,3,3]
dest=Path('research/experiments/checkpoint_6593');dest.mkdir(exist_ok=True)
claims_path=Path('research/CLAIMS.json');claims=json.loads(claims_path.read_text());assert len(claims['claims'])==784
deps=['C-'+Path(p).stem.removesuffix('_certificate').upper().replace('_','-')for p in inp['parents']]
assert set(deps)<={c['id']for c in claims['claims']}
claims['updated_date']=datetime.datetime.now(datetime.timezone.utc).date().isoformat()
claims['claims'].append({
    'id':'C-'+slug.upper().replace('_','-'),
    'title':'二重根係数面の固定六表示を標識仮定なしで全閉AS排除',
    'statement':inp['scope']+' The declared base now only requires k*tau*(k^2-1)*(tau-4)unit; k=-1/2 included. Polynomial Ktilde=k*J is proved necessary, with J globally monic in v5, by tenactualQ/all21rows five identities and P(qhat)=0/qhat0=k^2*tauunit. Actual generic D only has two additional primitive tau-linear coefficient curves F1/F2. On each, three114actualsource/126wordrow P*Ktilde integer identities; actual Ddegrees84/84/170 and149/149/258, gcds(k-1)^2 and(k-1)^2(k+1)^3, so all closed curve points covered. Curve A/B coprime and every QQ/k/A normalization recorded. Seven new actualnonminor target+1 negatives with identicalsources and samecoefficients rejected. For k=-1/2, nonsingular J-v5 fullfive chart, every52 rawQ/Phi/P/marker pullback scale checked as QQ/tauunit, two59actualsource/all70rows two-target integer frames with actual lcmDdegrees14/24 and gcd tau(tau4)^2, two realnegativecases rejected. Global identity8kKtilde=3k^2M0+M1-2M2 implies all3markerszero. Closed original plane equality and rank3 minor-192k^3 apply across khalf. Parent784 fully rebuilt and reverified as well; no externalCAS/FireFly. '+str(cert['seconds'])+'s/'+str(cert['pinned_files'])+'pins fresh isolated PASS. Original flat-six containment/L-A closed necessity and rankdrop loci, other charts, full AS4, audit and novelty remain OPEN.',
    'proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],
    'evidence':[
        {'path':'research/proofs/'+slug.upper()+'.tex','locator':'QBDCF1–10; only flat-six containment assumed; global J is necessary and kappa=-1/2 included'},
        {'path':'code/first_I_double_cubic_closed_flat_six.py','locator':'fresh sources/all-word integer identities/nine new actual negatives plus eight in the rebuilt parent/closed domains/plane equality'},
        {'path':'code/verify_'+slug+'.py','locator':str(cert['seconds'])+'s isolated independent scratch verification'},
        {'path':str(ip),'locator':'599 frozen input pins'},
        {'path':str(cp),'locator':cert['status']},
        {'path':str(dest/'6591_closed_flat_six_PDF_QA.json'),'locator':'three updated PDFs, stable references, blank authors, unchanged overfull baseline'},
        {'path':str(dest/'6591_closed_flat_six_visual_QA.json'),'locator':'all new proof notes pages and adjacent pages plus plan actually viewed'}],
    'limitations':inp['limitations']})
claims_path.write_text(json.dumps(claims,ensure_ascii=False,indent=2)+'\n')
for number in [6590,6591,6593]:
    for p in Path('work').glob(str(number)+'_*'):
        if not p.is_file()or p.suffix not in ['.py','.json','.txt','.gz']:continue
        target=dest/p.name
        if p.stat().st_size>100000 and p.suffix!='.gz':
            with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
        else:shutil.copy2(p,target)
print('REGISTERED_FORMAL785_ALL_CLOSED_FIXED_FLAT_SIX_AS_EXCLUSION_INCLUDING_KAPPA_HALF',cert['seconds'],cert['pinned_files'],'PDFpages',[r['pages']for r in qa],flush=True)
