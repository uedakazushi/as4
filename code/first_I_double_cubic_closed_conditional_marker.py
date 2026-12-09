"""Closed two-parameter marker exclusion conditional on flat-six and K.

The old generic verifier rebuilds sources only. Closed geometry here uses
eight all-row integer identities, exact curve restrictions, and a unit minor.
"""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from first_I_double_cubic_conditional_marker_exclusion import verify_conditional_marker_exclusion
from first_I_double_cubic_generic_necessity import flint_flags

def sha(path):
    with Path(path).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verify_closed_conditional_marker(root,inp,scratch):
    root=Path(root).resolve();scratch=Path(scratch).resolve();started=time.monotonic()
    parent=json.load(open(root/inp['source_parent_input']))
    fresh=verify_conditional_marker_exclusion(root,parent,scratch)
    assert fresh['status']=='PASS_CONDITIONAL_GENERIC_DOUBLE_THREE_ADDITIONAL_LINEAR_FOUR_POINT_SET_NON_AS'
    work=scratch/'work';stages=[]
    for item in inp['archive_sources']:
        raw=(root/item['archive']).read_bytes();payload=gzip.decompress(raw)if item['gzip']else raw
        assert hashlib.sha256(payload).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(payload)
    def run(command,label,expected=0):
        print('BEGIN_CLOSED_CONDITIONAL_MARKER',label,time.monotonic()-started,flush=True)
        with(work/(label+'.txt')).open('w')as log:
            p=subprocess.Popen(list(map(str,command)),cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            for line in p.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
            assert p.wait()==expected,('CLOSED_MARKER_STAGE_FAILED',label,str(scratch))
        stages.append({'label':label,'seconds':time.monotonic()-started})
    integer=work/'integer_rows';run(['g++','-O2','-std=c++17','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flint_flags(root),'-lz','-o',integer],'compile_all_word_integer_checker')
    positives=[];negatives=[]
    for frame in inp['frames']:
        builder=frame['builder'];matrix=work/frame['matrix'];prefix=frame['proof_prefix']
        run([sys.executable,work/builder],builder)
        assert sha(matrix)==frame['matrix_sha256']
        proposal=work/(prefix+'_proposal.txt')
        with proposal.open('w')as f:
            for target,path in enumerate(frame['integer_literals']):
                data=json.load(gzip.open(root/path,'rt'));assert data['target_key']==100000+target
                for num in data['cleared_residual_source_numerators']:f.write('('+num+')/('+data['common_denominator']+');\n')
        run([integer,matrix,proposal,'work/'+prefix,'4'],prefix+'_all70rows')
        report=json.load(open(work/(prefix+'.json')))
        assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(report['source_functions_per_target'],report['targets'],report['all_rows_checked'])==(59,2,70)
        positives.append(report)
        neg=prefix+'_negative';run([sys.executable,work/'6462_fixed_actual_frame_and_negative.py','negative',matrix,'work/'+neg],neg+'_actual_mutation')
        mutation=json.load(open(work/(neg+'.json')));assert mutation['all_source_bytes_unchanged']
        run([integer,'work/'+neg+'.bin',proposal,'work/'+neg+'_integer','4'],neg+'_reject',1)
        assert 'ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(mutation['row'])in(work/(neg+'_reject.txt')).read_text();negatives.append(mutation)
    run([sys.executable,work/'6536_native_eight_frame_closed_domain_cover.py'],'fresh_actual_integer_denominator_closed_cover')
    cover=json.load(open(work/'6536_native_eight_frame_closed_domain_cover.json'))
    assert cover['status']=='PASS_EIGHT_ACTUAL_INTEGER_FRAMES_COVER_ALL_CLOSED_K_TAU_WITH_K_TAU_KSQUARED_MINUSONE_TAU_MINUSFOUR_UNITS'and not cover['uncovered_cases']
    run([sys.executable,work/'6539_general_closed_marker_plane_audit.py'],'all_closed_original_plane_equality_and_all_normalizers')
    plane=json.load(open(work/'6539_general_closed_marker_plane_audit.json'))
    assert plane['status']=='PASS_ALL_CLOSED_BIVARIATE_FLAT_SIX_MARKER_KERNEL_EQUALS_ORIGINAL_AS_EXCLUDED_PLANE_ON_DECLARED_BASE'
    assert plane['marker_rank3_minor']=='-192*k^3'
    for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
    return {'status':'PASS_CONDITIONAL_FLAT_SIX_AND_K_ALL_CLOSED_BIVARIATE_BASE_AS_EXCLUSION_BY_EIGHT_INTEGER_MARKER_FRAMES','scope':inp['scope'],'old_generic_parent_used_only_for_fresh_sources_not_closed_geometry':True,'all_original_sources_independently_rebuilt':True,'all_eight_integer_all70x2_reports':positives,'all_eight_actual_nonminor_target_plus_one_negatives':negatives,'actual_denominator_closed_cover':cover,'closed_marker_plane_equality_and_unit_contents':plane,'normalized_K_and_full_five_kernel_require_two_k_plus_one_unit':True,'original_candidate_flat_six_containment_assumed':True,'K_zero_assumed':True,'original_L_A_K_all_closed_necessity_proved':False,'candidate_point_count_or_reducedness_claimed':False,'CAS_or_FireFly_invoked_in_verification':False,'full_AS4_complete':False,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}
