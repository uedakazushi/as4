"""Fresh all-row necessity of A0,A1,A2 on the kappa=2 closed curve."""
from pathlib import Path
import gzip,hashlib,json,shutil,subprocess,sys,tempfile,time

def verify_ktwo_closed_additional_linears(root,inp,scratch):
    root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True)
    base=scratch/'pinned_replay_bundle';base.mkdir();work=base/'work';work.mkdir();started=time.monotonic()
    for name in ['code','research_inputs','research','certificates']:(base/name).symlink_to(root/name,target_is_directory=True)
    for item in inp['archive_work_sources']:
        raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw)if item['gzip']else raw
        assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
    (work/'6463_closed_A_expected_artifacts.json').write_text(json.dumps(inp['expected_artifact_sha256'])+'\n')
    with(scratch/'fresh_all_four_frames.log').open('w')as log:
        proc=subprocess.Popen([sys.executable,work/'6461_fresh_conditional_A_source_and_four_frames.py'],cwd=base,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        for line in proc.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
        assert proc.wait()==0,('FRESH_CLOSED_ADDITIONAL_A_FAILED',str(scratch))
    report=json.load(open(work/'6461_fresh_conditional_A_source_binding.json'))
    assert report['status']=='PASS_FRESH_ORIGINAL_KAPPA2_CONDITIONAL_NINE_SOURCE_ALL_CLOSED_ADDITIONAL_A3_NECESSITY_OUTSIDE_KNOWN_S_WITH_FIXED_TAU3_AND_FOUR_REAL_NEGATIVES'
    assert len(report['all_four_positive_integer_reports'])==len(report['all_four_actual_unselected_word_negatives'])==4
    for r in report['all_four_positive_integer_reports']:assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(r['source_functions_per_target'],r['targets'],r['all_rows_checked'])==(154,3,183)
    assert all(r['all_source_bytes_unchanged']for r in report['all_four_actual_unselected_word_negatives'])
    assert report['three_polynomial_frames_cover_except_tau3_verified_by_exact_univariate_gcd']['common_outside_known_S_degree']==1
    assert report['fixed_tau3_direct_three_PA_memberships_no_free_Pw_as_source']
    assert report['stages'][-1]['stage']=='fresh_three_actual_integer_denominators_closed_gcd'
    for p,status in inp['parents'].items():assert json.load(open(root/p))['status']==status
    inner=Path(report['scratch']).resolve();assert inner.parent==Path(tempfile.gettempdir()).resolve()and inner.name.startswith('as4-k2-four-A-');shutil.rmtree(inner)
    return {'status':'PASS_FIXED_KAPPA2_ALL_CLOSED_NONZERO_TAU_AS_CANDIDATES_REQUIRE_THREE_ADDITIONAL_A_ROWS','scope':inp['scope'],'fresh_four_frame_verification':report,'all_parent_original_L3_and_known_tau_exclusions_bound':True,'all_closed_tau3_exception_discharged_by_exact_constant_integer_identities':True,'full_A3_kernel_and_closed_marker_geometry_exclusion_proved':False,'fixed_kappa2_AS_exclusion_proved':False,'other_coefficient_charts_classified':False,'full_AS4_complete':False,'CAS_or_FireFly_invoked':False,'finite_field_only_guides_actual_source_subset_not_rank_upper_bound':True,'independent_audit':'pending','novelty':'unsearched','seconds':time.monotonic()-started}
