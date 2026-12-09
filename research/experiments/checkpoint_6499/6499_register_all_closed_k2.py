from pathlib import Path
import datetime,gzip,hashlib,json,shutil

slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_all_closed_AS_exclusion'
ip=Path('research_inputs/'+slug+'.json');inp=json.loads(ip.read_text())
cp=Path('certificates/'+slug+'_certificate.json');cert=json.loads(cp.read_text())
assert cert['status']=='PASS_ENTIRE_FIXED_KAPPA2_DOUBLE_ROOT_COEFFICIENT_CURVE_ALL_CLOSED_T_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS'
assert cert['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()
assert cert['pinned_files']==814
for p,h in inp['pinned_sha256'].items():
    with open(p,'rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,p
qa=json.load(open('work/6498_all_closed_k2_PDF_QA.json'))
visual=json.load(open('work/6498_all_closed_k2_visual_QA.json'))
assert visual['status']=='PASS_ACTUALLY_VIEWED_ALL_NEW_K2_ALL_CLOSED_PROOF_AND_ADJACENT_NOTES_AND_PLAN'
for r in qa:
    assert r['references_stable']and r['author_blank']
    assert r['pdf_sha256']==hashlib.sha256(Path(r['document']+'.pdf').read_bytes()).hexdigest()
    assert visual['pdf_sha256'][r['document']]==r['pdf_sha256']
assert [r['overfull_hboxes']for r in qa]==[0,3,3]
dest=Path('research/experiments/checkpoint_6499');dest.mkdir(exist_ok=True)
claims_path=Path('research/CLAIMS.json');claims=json.loads(claims_path.read_text());assert len(claims['claims'])==782
deps=['C-'+Path(p).stem.removesuffix('_certificate').upper().replace('_','-')for p in inp['parents']]
assert set(deps)<={c['id']for c in claims['claims']}
claims['updated_date']=datetime.datetime.now(datetime.timezone.utc).date().isoformat()
claims['claims'].append({
    'id':'C-'+slug.upper().replace('_','-'),
    'title':'固定二重根係数κ2の元P可逆chartをT零も含む全閉値でAS排除',
    'statement':inp['scope']+' Fresh original N/C, original L3 and additional A3 necessities via pinned parents781/782; actual additional rankdrop tau6over7 handled from1203originalnine sources+9Pw,312constant eliminations,154actualsources+6FREEPw and all183x3 integer identities, derived F and G rank6 with concatenation rank6. K generic all21x5 identities and tau13over10 all21x5 plus tauhalf P*K all126x1; no false quadratic membership at half. Two distinct59actualsource frames for P5*M0/P5*M1, each all70x2 integer identities, fresh actual denominator lcm degrees14/30 gcd tau(tau4)^2. Six actual nonminor word-row+1 negatives with the same proof coefficients and every source unchanged. All removed parameter contents and normalizers rechecked as units. Marker rank3 at all closed coefficients by explicit Bezout of two3minors; fresh original plane and nine/six frame equality in all components; parent768 excludes entire plane. Tzero parent750 with Delta=0. '+str(cert['seconds'])+'s/'+str(cert['pinned_files'])+'pins isolated fresh native PASS, no CAS/FireFly. Other Pzero charts, full coefficient surface, full AS4, audit and novelty OPEN.',
    'proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],
    'evidence':[
        {'path':'research/proofs/'+slug.upper()+'.tex','locator':'QBDKAC1–8; selected original chart only; all closed T including zero'},
        {'path':'code/first_I_double_cubic_ktwo_all_closed_exclusion.py','locator':'fresh sources/all-word integer identities/six actual negatives/closed domains/plane equality'},
        {'path':'code/verify_'+slug+'.py','locator':str(cert['seconds'])+'s isolated independent scratch verification'},
        {'path':str(ip),'locator':'814 frozen input pins'},
        {'path':str(cp),'locator':cert['status']},
        {'path':str(dest/'6498_all_closed_k2_PDF_QA.json'),'locator':'three updated PDFs, stable references, blank authors, unchanged overfull baseline'},
        {'path':str(dest/'6498_all_closed_k2_visual_QA.json'),'locator':'all new proof notes pages and adjacent pages plus plan actually viewed'}],
    'limitations':inp['limitations']})
claims_path.write_text(json.dumps(claims,ensure_ascii=False,indent=2)+'\n')
for number in [6497,6498,6499]:
    for p in Path('work').glob(str(number)+'_*'):
        if not p.is_file()or p.suffix not in ['.py','.json','.txt','.gz']:continue
        target=dest/p.name
        if p.stat().st_size>100000 and p.suffix!='.gz':
            with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
        else:shutil.copy2(p,target)
print('REGISTERED_FORMAL783_WHOLE_K2_CURVE_ALL_CLOSED_T_NON_AS',cert['seconds'],cert['pinned_files'],'PDFpages',[r['pages']for r in qa],flush=True)
