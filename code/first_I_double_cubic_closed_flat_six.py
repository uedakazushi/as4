"""All-closed K necessity and AS exclusion in the fixed flat-six frame."""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from first_I_double_cubic_closed_conditional_marker import verify_closed_conditional_marker

def sha(path):
    with Path(path).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verify_closed_flat_six(root,inp,scratch):
    root=Path(root).resolve();scratch=Path(scratch).resolve();started=time.monotonic()
    parent_inp=json.load(open(root/inp['conditional_closed_parent_input']))
    parent=verify_closed_conditional_marker(root,parent_inp,scratch)
    assert parent['status']=='PASS_CONDITIONAL_FLAT_SIX_AND_K_ALL_CLOSED_BIVARIATE_BASE_AS_EXCLUSION_BY_EIGHT_INTEGER_MARKER_FRAMES'
    work=scratch/'work';integer=work/'integer_rows';assert integer.is_file();stages=[]
    for item in inp['archive_sources']:
        raw=(root/item['archive']).read_bytes();payload=gzip.decompress(raw)if item['gzip']else raw
        assert hashlib.sha256(payload).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(payload)
    def run(command,label,expected=0):
        print('BEGIN_CLOSED_FLAT_SIX',label,time.monotonic()-started,flush=True)
        with(work/(label+'.txt')).open('w')as log:
            p=subprocess.Popen(list(map(str,command)),cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            for line in p.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
            assert p.wait()==expected,('CLOSED_FLAT_SIX_STAGE_FAILED',label,str(scratch))
        stages.append({'label':label,'seconds':time.monotonic()-started})
    run([sys.executable,work/'6580_half_kappa_global_J_five_model.py'],'half_kappa_global_J_actual_five_model')
    positives=[];negatives=[]
    for frame in inp['K_frames']+inp['half_frames']:
        run([sys.executable,work/frame['builder'],*frame['builder_args']],frame['proof_prefix']+'_fresh_source')
        matrix=work/frame['matrix'];assert sha(matrix)==frame['matrix_sha256']
        prefix=frame['proof_prefix'];proposal=work/(prefix+'_proposal.txt')
        with proposal.open('w')as f:
            for key,path in zip(frame['target_keys'],frame['integer_literals']):
                d=json.load(gzip.open(root/path,'rt'));assert d['target_key']==key
                for n in d['cleared_residual_source_numerators']:f.write('('+n+')/('+d['common_denominator']+');\n')
        run([integer,matrix,proposal,'work/'+prefix,'4'],prefix+'_all_word_rows')
        r=json.load(open(work/(prefix+'.json')));assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
        assert(r['source_functions_per_target'],r['targets'],r['all_rows_checked'])==(frame['sources'],len(frame['target_keys']),frame['all_word_rows']);positives.append(r)
        neg=prefix+'_negative';run([sys.executable,work/'6462_fixed_actual_frame_and_negative.py','negative',matrix,'work/'+neg],neg+'_actual_mutation')
        mutation=json.load(open(work/(neg+'.json')));assert mutation['all_source_bytes_unchanged']
        run([integer,'work/'+neg+'.bin',proposal,'work/'+neg+'_integer','4'],neg+'_reject',1)
        assert 'ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(mutation['row'])in(work/(neg+'_reject.txt')).read_text();negatives.append(mutation)
    run([sys.executable,work/'6576_all_closed_flat_six_K_domain_audit.py'],'fresh_actual_K_denominator_all_closed_domain_audit')
    audit=json.load(open(work/'6576_all_closed_flat_six_K_domain_audit.json'))
    assert audit['status']=='PASS_FIXED_FLAT_SIX_POLYNOMIAL_KTILDE_NECESSARY_ALL_CLOSED_BASE_GENERIC21_AND_BOTH_CURVES126'
    assert all(c['remaining_bad_degree']==0 for c in audit['curves'])
    run([sys.executable,work/'6588_half_kappa_J_closed_marker_audit.py'],'half_kappa_actual_domains_global_J_and_original_plane')
    half=json.load(open(work/'6588_half_kappa_J_closed_marker_audit.json'))
    assert half['status']=='PASS_KAPPA_MINUS_HALF_ALL_CLOSED_TAU_UNIT_TAU_NOT4_FLAT_SIX_CANDIDATES_IN_ORIGINAL_AS_EXCLUDED_PLANE'
    for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
    return {'status':'PASS_FIXED_FLAT_SIX_ALL_CLOSED_BIVARIATE_BASE_GLOBAL_J_NECESSARY_AND_ORIGINAL_CANDIDATES_NON_AS','scope':inp['scope'],'conditional_closed_marker_parent_fresh_native':parent,'all_seven_Ktilde_positive_integer_reports':positives[:7],'all_seven_Ktilde_actual_nonminor_plus_one_negatives':negatives[:7],'both_half_marker_positive_integer_reports':positives[7:],'both_half_marker_actual_nonminor_plus_one_negatives':negatives[7:],'half_kappa_global_J_audit':half,'K_all_closed_actual_denominator_audit':audit,'K_zero_assumed':False,'polynomial_Ktilde_and_global_J_zero_proved_all_closed_on_declared_base':True,'normalized_K_zero_proved_where_defined':True,'original_candidate_fixed_flat_six_containment_still_assumed':True,'original_L_A_all_closed_necessity_proved':False,'candidate_reducedness_or_point_count_claimed':False,'CAS_or_FireFly_invoked_in_verification':False,'full_AS4_complete':False,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}
