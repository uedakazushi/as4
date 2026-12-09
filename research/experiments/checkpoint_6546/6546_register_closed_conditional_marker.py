from pathlib import Path
import datetime,gzip,hashlib,json,shutil

slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_conditional_marker_exclusion'
ip=Path('research_inputs/'+slug+'.json');inp=json.loads(ip.read_text())
cp=Path('certificates/'+slug+'_certificate.json');cert=json.loads(cp.read_text())
assert cert['status']=='PASS_CONDITIONAL_FLAT_SIX_AND_K_ALL_CLOSED_BIVARIATE_BASE_AS_EXCLUSION_BY_EIGHT_INTEGER_MARKER_FRAMES'
assert cert['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()
assert cert['pinned_files']==571
for p,h in inp['pinned_sha256'].items():
    with open(p,'rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,p
qa=json.load(open('work/6544_closed_conditional_marker_PDF_QA.json'))
visual=json.load(open('work/6544_closed_conditional_marker_visual_QA.json'))
assert visual['status']=='PASS_ACTUALLY_VIEWED_ALL_NEW_CLOSED_CONDITIONAL_MARKER_PROOF_AND_ADJACENT_NOTES_AND_PLAN'
for r in qa:
    assert r['references_stable']and r['author_blank']
    assert r['pdf_sha256']==hashlib.sha256(Path(r['document']+'.pdf').read_bytes()).hexdigest()
    assert visual['pdf_sha256'][r['document']]==r['pdf_sha256']
assert [r['overfull_hboxes']for r in qa]==[0,3,3]
dest=Path('research/experiments/checkpoint_6546');dest.mkdir(exist_ok=True)
claims_path=Path('research/CLAIMS.json');claims=json.loads(claims_path.read_text());assert len(claims['claims'])==783
deps=['C-'+Path(p).stem.removesuffix('_certificate').upper().replace('_','-')for p in inp['parents']]
assert set(deps)<={c['id']for c in claims['claims']}
claims['updated_date']=datetime.datetime.now(datetime.timezone.utc).date().isoformat()
claims['claims'].append({
    'id':'C-'+slug.upper().replace('_','-'),
    'title':'固定六表示とK条件下で二重根係数面の明示基底を全閉AS排除',
    'statement':inp['scope']+' Originalnine/six/fiveQ15/Phi33/P rebuilt from originalN/C. Eight distinct actual59source frames with two P5*marker targets, all70quarticwordrows exactintegerNN each, and eight actualnonminorrow+1 negatives with identicalsourcebytes and samecoefficients rejected. ActualD domain cover of allclosed k*tau*(k^2-1)*(tau-4)unit proved by splitting firstD into k2, irreduciblequadratic q and three primitive tau-linear curves f/g/h. Exact univariate gcd on entire rational curves (coefficient gcd(A,B)=1), k2 QQ[tau], and QQ[u]/(2u^2+u+2)[tau] for both conjugates; all residual bad factors are declared units. No bivariategcd cover inference. All parametercontents only k/tau units. Normalized K=0 is assumed; fullfivekernel requires 2k+1unit. Marker minor045=-192k^3 gives rank3 allclosed. Original plane identityblock and all36 G9Pi9=kPi,27 G6Pi6=kPi9,9 MPi6=0 coefficients checked, all plane denominators are declared units. Parent768 excludes plane. '+str(cert['seconds'])+'s/'+str(cert['pinned_files'])+'pins isolated fresh native PASS, no CAS/FireFly. Original L/A/K allclosed necessity, sixcontainment, excluded coefficients, other charts, full AS4, audit and novelty remain OPEN.',
    'proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],
    'evidence':[
        {'path':'research/proofs/'+slug.upper()+'.tex','locator':'QBDCC1–8; flat-six containment and K=0 are explicit assumptions; declared coefficient base only'},
        {'path':'code/first_I_double_cubic_closed_conditional_marker.py','locator':'fresh sources/all-word integer identities/eight actual negatives/closed domains/plane equality'},
        {'path':'code/verify_'+slug+'.py','locator':str(cert['seconds'])+'s isolated independent scratch verification'},
        {'path':str(ip),'locator':'571 frozen input pins'},
        {'path':str(cp),'locator':cert['status']},
        {'path':str(dest/'6544_closed_conditional_marker_PDF_QA.json'),'locator':'three updated PDFs, stable references, blank authors, unchanged overfull baseline'},
        {'path':str(dest/'6544_closed_conditional_marker_visual_QA.json'),'locator':'all new proof notes pages and adjacent pages plus plan actually viewed'}],
    'limitations':inp['limitations']})
claims_path.write_text(json.dumps(claims,ensure_ascii=False,indent=2)+'\n')
for number in [6543,6544,6546]:
    for p in Path('work').glob(str(number)+'_*'):
        if not p.is_file()or p.suffix not in ['.py','.json','.txt','.gz']:continue
        target=dest/p.name
        if p.stat().st_size>100000 and p.suffix!='.gz':
            with gzip.GzipFile(str(target)+'.gz','wb',mtime=0)as f:f.write(p.read_bytes())
        else:shutil.copy2(p,target)
print('REGISTERED_FORMAL784_CLOSED_CONDITIONAL_BIVARIATE_MARKER_PLANE_EXCLUSION',cert['seconds'],cert['pinned_files'],'PDFpages',[r['pages']for r in qa],flush=True)
