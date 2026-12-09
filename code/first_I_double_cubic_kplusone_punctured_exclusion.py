"""Fresh rational congruence proofs for both axis fibres, and curve coverage."""
from pathlib import Path
import gzip, hashlib, json, subprocess, sys, time
from flint import fmpq_mpoly_ctx
from first_I_double_cubic_generic_necessity import flint_flags


def verify_punctured_curve_exclusion(root, inp, scratch):
    root, scratch = Path(root).resolve(), Path(scratch).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    work = scratch/'work'
    work.mkdir()
    for name in ('code', 'research_inputs', 'certificates', 'research'):
        (scratch/name).symlink_to(root/name, target_is_directory=True)
    for item in inp['archive_sources']:
        data = (root/item['archive']).read_bytes()
        payload = gzip.decompress(data) if item['gzip'] else data
        assert hashlib.sha256(payload).hexdigest() == item['uncompressed_sha256']
        (work/item['scratch_name']).write_bytes(payload)
    started = time.monotonic()
    stages = []

    def run(command, name):
        with (work/(name+'.log')).open('w') as log:
            process = subprocess.Popen(list(map(str, command)), cwd=scratch,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                       text=True)
            for line in process.stdout:
                log.write(line)
                log.flush()
                print(line.rstrip(), flush=True)
            assert process.wait() == 0, ('FRESH_AXIS_STAGE_FAILED', name)
        stages.append({'stage': name, 'elapsed': time.monotonic()-started})

    def script(name, args=(), label=None):
        run([sys.executable, work/name, *args], label or name)

    native = work/'6099_curve_exact_integer_rows'
    run(['g++', '-std=c++17', '-O2', '-fopenmp',
         root/'code/first_I_double_cubic_exact_integer_rows.cpp',
         *flint_flags(root), '-lz', '-o', native], 'integer_backend_compile')
    script('6141_prepare_axis_curve_fibres.py')
    results = []
    for axis in inp['axes']:
        label = axis['label']
        source = 'work/'+label+'_source'
        matrix = 'work/'+label+'_matrix'
        positive = 'work/'+label+'_positive'
        proposal = work/(label+'_proposal.txt')
        script('6146_axis_rational_congruence_source.py',
               [axis['k'], label, source], label+'_rational_source')
        original = json.load(open(scratch/(source+'.json')))
        assert original['status'] == 'PASS_EXACT_QQ_AXIS_ORIGINAL_C_RATIONAL_CONGRUENCE_AND_ALL495_PFAFFIANS_SOURCE_ONLY'
        assert original['all_original_N_terms_divisibility_verified'] == 228
        assert original['all15Q_P_and33Pf_exact_proportional_to_independent_r_descent']
        assert len(original['original_all495_Pf8']) == 495
        assert original['tau'] == '-1/2'
        script('6148_axis_constant_combined_module.py',
               [source+'.json', matrix], label+'_source_matrix')
        meta = json.load(open(scratch/(matrix+'.json')))
        assert hashlib.sha256((scratch/(matrix+'.bin')).read_bytes()).hexdigest() == axis['matrix_sha256']
        assert (meta['source_rank'], meta['combined_rank'], meta['all_rows']) == (1121, 1126, 1360)
        assert meta['free_Pw_indices'] == list(range(5))
        assert meta['dependent_Pw_indices'] == list(range(5, 12))
        with proposal.open('w') as out:
            for a, path in enumerate(axis['integer_witnesses']):
                obj = json.load(gzip.open(root/path, 'rt'))
                assert obj['target_key'] == 3005+a
                denominator = int(obj['common_denominator'])
                numerators = list(map(int, obj['cleared_residual_source_numerators']))
                assert denominator > 0 and len(numerators) == 1126
                for n in numerators:
                    out.write('('+str(n)+')/('+str(denominator)+');\n')
        run([native, matrix+'.bin', proposal, positive, '4'], label+'_all1360_positive')
        exact = json.load(open(scratch/(positive+'.json')))
        assert exact['status'] == 'PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
        assert (exact['source_functions_per_target'], exact['targets'], exact['all_rows_checked']) == (1126, 7, 1360)
        assert [r['target_key'] for r in exact['records']] == list(range(3005, 3012))
        negative = 'work/'+label+'_negative'
        script('6156_axis_actual_unselected_row_negative.py',
               [matrix+'.bin', str(proposal), positive, negative],
               label+'_actual_unselected_negative')
        control = json.load(open(scratch/(negative+'_control.json')))
        assert control['status'] == 'PASS_ACTUAL_AXIS_UNSELECTED_TARGET_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_INTEGER_LITERAL'
        model = 'work/'+label+'_five_model'
        script('6154_axis_seven_linear_five_model.py',
               [source+'.json', matrix+'.json', positive, model], label+'_seven_linears_and_full_kernel')
        five = json.load(open(scratch/(model+'.json')))
        assert len(five['necessary_linear_witnesses']) == 7
        assert five['free_original_coordinate_indices'] == list(range(5))
        # The last five source columns are free Pw terms. The helper moves
        # them to the left; they are never assumed to vanish.
        assert all(r['free_Pw_source_terms'] == 5 and r['original_source_terms'] == 1121
                   for r in five['necessary_linear_witnesses'])
        small = 'work/'+label+'_small'
        script('6155_axis_small_linear_reduction.py',
               [model+'.json', small], label+'_three_more_linears_and_plane')
        plane = json.load(open(scratch/(small+'.json')))
        assert plane['status'] == 'PASS_NATIVE_AXIS_ALL_ORIGINAL_CANDIDATES_FORCED_IN_PARENT_NON_AS_PLANE'
        assert plane['final_coordinate_count'] == 2
        assert plane['all_plane_denominators_nonzero']
        assert all(r['zero'] for r in plane['all12_parent_plane_coordinate_identities'])
        assert len(plane['iterations']) == 1
        iteration = plane['iterations'][0]
        assert (iteration['variables_before'], iteration['selected_actual_source_count'],
                iteration['combined_basis_size']) == (5, 63, 65)
        assert iteration['free_Pw_indices'] == [0, 1]
        assert len(iteration['identities']) == 3
        assert all(r['all_degree4_rows_verified'] == 70 for r in iteration['identities'])
        results.append({'k': axis['k'], 'tau': original['tau'],
                        'original_N_term_congruence_checks': 228,
                        'original_all495_Pf8_fresh': True, 'all1360_integer_rows': exact,
                        'same_proposal_actual_unselected_row_corruption_rejected': True,
                        'combined_free_Pw_not_assumed_vanishing': True,
                        'seven_necessary_linears_full_five_kernel': True,
                        'three_more_linears_native_all70_integer_identities': True,
                        'all12_original_plane_identities_over_QQ': True,
                        'all_parameter_root_choices_covered_by_unit_congruence': True,
                        'NON_AS_by_parent768': True})
    assert len(results) == 2 and {r['k'] for r in results} == {'-2', '-1/2'}
    pc = fmpq_mpoly_ctx.get(('k',))
    k = pc.gen(0)
    S = k*(k*k-1)*(k*k+1)*(k+2)*(2*k+1)
    assert S == k*(k-1)*(k+1)*(k*k+1)*(k+2)*(2*k+1)
    for path, expected in inp['coverage_parents'].items():
        assert json.load(open(root/path))['status'] == expected
    return {'status': 'PASS_ALL_CLOSED_KPLUSONE_CURVE_EXCEPT_K_SQUARED_PLUS_ONE_ORIGINAL_PUNIT_RANK6_NON_AS',
            'scope': inp['scope'], 'fresh_axis_fibre_results': results,
            'coefficient_curve_coverage': {'S_unit': 'parent774',
                'k_equals_1': 'all_closed_triple_cubic_parent',
                'k_equals_minus1': 'all_closed_double_minusone_parent',
                'k_equals_minus2_or_minus_half': 'both fresh native axis proofs',
                'k_equals_0': 'excluded by r unit',
                'remaining_unclassified': 'k²+1=0, tau=2'},
            'both_Nakayama_signs': True,
            'three_construction_linears_assumed_on_axes': False,
            'original495_Pf8_used_on_axes': True,
            'CAS_or_FireFly_invoked': False,
            'exact_candidate_count_or_reduced_scheme_asserted': False,
            'remaining_two_coefficients_classified': False,
            'stages': stages, 'independent_audit': 'pending',
            'novelty': 'unsearched', 'full_AS4_complete': False,
            'seconds': time.monotonic()-started}
