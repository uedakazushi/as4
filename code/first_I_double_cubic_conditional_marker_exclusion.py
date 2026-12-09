"""Fresh original-source replay of the conditional generic marker reduction.

The additional three linear forms are assumptions.  This module never uses
finite-field membership proposals or an external computer algebra system.
Archived Python source and literal assumptions are reproduced in fresh scratch.
"""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly


def verify_conditional_marker_exclusion(root,inp,scratch):
    root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True)
    started=time.monotonic();work=scratch/'work';work.mkdir()
    for name in ['code','research_inputs','certificates','research']:
        (scratch/name).symlink_to(root/name,target_is_directory=True)
    for item in inp['archive_sources']:
        src=root/item['archive'];dest=work/item['scratch_name']
        payload=gzip.decompress(src.read_bytes())if item['gzip']else src.read_bytes()
        assert hashlib.sha256(payload).hexdigest()==item['uncompressed_sha256']
        dest.write_bytes(payload)
    assumptions=json.load(open(work/'5900_conditional_parameter_module.json'))['targets']
    assert inp['additional_linear_forms']==assumptions
    parameter_context=fmpq_mpoly_ctx.get(('k','tau'))
    for factored,row in zip(inp['displayed_factored_coefficients'],assumptions):
        assert len(factored)==9
        for printed,literal in zip(factored,row['linear_coefficients']):
            assert fmpq_mpoly(printed,parameter_context)==fmpq_mpoly(literal,parameter_context)
    command=[sys.executable,str(work/'5947_source_bound_conditional_marker_replay.py')]
    with(scratch/'fresh_replay.txt').open('w')as log:
        process=subprocess.Popen(command,cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert process.stdout is not None
        for line in process.stdout:
            log.write(line);log.flush();print(line.rstrip(),flush=True)
        assert process.wait()==0,('FRESH_CONDITIONAL_REPLAY_FAILED',str(scratch/'fresh_replay.txt'))
    fresh=json.load(open(work/'5947_source_bound_conditional_marker_replay.json'))
    assert fresh['status']=='PASS_FRESH_ORIGINAL_N_C_CONDITIONAL_SIX_SPACE_FULL_MARKER_EXCLUSION_CHAR0'
    for p,h in fresh['source_sha256'].items():assert hashlib.sha256((scratch/p).read_bytes()).hexdigest()==h
    for p,h in fresh['result_sha256'].items():assert hashlib.sha256((scratch/p).read_bytes()).hexdigest()==h
    pencil=json.load(open(work/'5943_five_marker_pencil_geometry.json'))
    endpoint=json.load(open(work/'5945_verify_marker_endpoint_lines.json'))
    plane=json.load(open(work/'5948_verify_simple_plane_matches_six_kernel.json'))
    k,tau=parameter_context.gens()
    rank_one=json.load(open(work/'5935_six_marker_rank_one_pencil.json'))
    for data,(n,d)in zip(rank_one['marker_combination'],[(parameter_context.constant(1),parameter_context.constant(1)),(parameter_context.constant(1),3*k*k),(parameter_context.constant(-2),3*k*k)]):
        assert fmpq_mpoly(data['n'],parameter_context)*d==fmpq_mpoly(data['d'],parameter_context)*n
    factor_data=json.load(open(work/'5944_marker_pencil_rank_drop_factors.json'))
    cubic_context=fmpq_mpoly_ctx.get(('k','tau','u'));kk,tt,uu=cubic_context.gens()
    actual=[fmpq_mpoly(item['factor'],cubic_context)for item in factor_data['factors']if item['degree_u']]
    expected=9*kk*kk*(kk*(kk-2)*tt+4)*uu*uu+6*kk*(kk-1)*tt*uu+tt
    assert len(actual)==1 and actual[0]/actual[0].leading_coefficient()==expected/expected.leading_coefficient()
    assert (6*k*(k-1)*tau)**2-4*(9*k*k*(k*(k-2)*tau+4))*tau==36*k*k*tau*(tau-4)
    assert pencil['kernel_P_zero']
    assert endpoint['status']=='PASS_EXACT_GENERIC_BASE_ALL_OUTSIDE_MARKER_PLANE_PUNIT_CANDIDATES_EXCLUDED_CONDITIONAL_FIVE_MODEL'
    assert len(endpoint['branches'])==2 and all(branch['rank']==3 and branch['P_fourth_power_divisible_by_Phi_gcd']for branch in endpoint['branches'])
    assert plane['status']=='PASS_FRESH_SIMPLE_MARKER_PLANE_EQUALS_KERNEL_OF_THREE_MARKERS_IN_CONDITIONAL_SIX_SPACE'
    assert not plane['candidate_scheme_reduced_claimed']
    return {
        'status':'PASS_CONDITIONAL_GENERIC_DOUBLE_THREE_ADDITIONAL_LINEAR_FOUR_POINT_SET_NON_AS',
        'scope':inp['scope'],'additional_three_linear_forms_assumed':True,
        'their_necessity_for_original_candidates_proved':False,
        'fresh_original_N_C_and_six_space_reconstructed':True,
        'quadric_rank_one_marker_K_and_all_five_lifts_verified':True,
        'pencil_cofactor_kernel_is_Pzero_middle_line':True,
        'all_twenty_five_four_minors_gcd_factored':True,
        'rank_drop_quadratic':'9*k^2*(k*(k-2)*tau+4)*u^2+6*k*(k-1)*tau*u+tau',
        'rank_drop_discriminant':'36*k^2*tau*(tau-4)',
        'both_endpoint_lines_checked_over_rational_cover':True,
        'both_binary_Phi0_Phi2_gcds_divide_P_fourth_power':True,
        'all_projective_candidate_infinity_cases_checked':True,
        'fresh_simple_marker_plane_equals_marker_kernel':True,
        'generic_candidate_point_set_has_exactly_four_points':True,
        'all_four_non_AS_by_pinned768':True,
        'reduced_candidate_scheme_asserted':False,
        'full_original_double_candidate_exhaustion':False,
        'all_closed_coefficient_classification':False,
        'both_Nakayama_signs_by_pinned_conjugation':True,
        'external_CAS_or_FireFly_used':False,
        'fresh_native_replay':fresh,'independent_audit':'pending',
        'novelty':'unsearched','full_AS4_complete':False,
        'seconds':time.monotonic()-started,
    }
