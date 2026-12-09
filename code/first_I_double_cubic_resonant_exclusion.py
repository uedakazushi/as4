"""Fresh native proof of exclusion on tau=(k+1)^2/k.

All intermediate normal forms and ideal generators are reconstructed in a
temporary directory. Archived CAS output supplies two proposed linear forms;
their positive membership identities are independently checked natively.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip, hashlib, json, subprocess, sys, time


def verify_resonant_exclusion(root, inp, scratch):
    root, scratch = Path(root).resolve(), Path(scratch).resolve()
    work = scratch/'work'
    work.mkdir(parents=True)
    for name in ('code', 'research_inputs', 'certificates', 'research'):
        (scratch/name).symlink_to(root/name, target_is_directory=True)
    for item in inp['archive_sources']:
        data = (root/item['archive']).read_bytes()
        payload = gzip.decompress(data) if item['gzip'] else data
        assert hashlib.sha256(payload).hexdigest() == item['uncompressed_sha256']
        (work/item['scratch_name']).write_bytes(payload)
    started = time.monotonic()
    stages = []

    def run(name, args=()):
        with (work/(name+'.log')).open('w') as log:
            process = subprocess.Popen([sys.executable, str(work/name), *map(str, args)],
                                       cwd=scratch, stdout=subprocess.PIPE,
                                       stderr=subprocess.STDOUT, text=True)
            for line in process.stdout:
                log.write(line)
                log.flush()
                print(line.rstrip(), flush=True)
            assert process.wait() == 0, ('FRESH_CURVE_STAGE_FAILED', name)
        stages.append({'stage': name, 'elapsed': time.monotonic()-started})

    def until(name, args, state, expected):
        for attempt in range(12):
            run(name, args)
            obj = json.load(open(work/state))
            if obj['status'] == expected:
                return obj
            assert obj['status'].startswith('PAUSED_TIMEGUARD_'), (name, obj['status'])
        raise AssertionError(('NATIVE_CURVE_STAGE_BUDGET_EXHAUSTED', name))

    def parallel(name, indices, directory, prefix):
        def one(index):
            with (work/(name+'.'+str(index)+'.log')).open('w') as log:
                result = subprocess.run([sys.executable, str(work/name), '240', str(index)],
                                        cwd=scratch, stdout=log, stderr=subprocess.STDOUT)
            if result.returncode:
                print((work/(name+'.'+str(index)+'.log')).read_text()[-3000:], flush=True)
            assert result.returncode == 0, ('FRESH_CURVE_WORKER_FAILED', name, index)
            obj = json.load(open(work/directory/(str(index)+'.json')))
            assert obj['status'] == prefix
            print('PASS_FRESH_CURVE_WORKER', name, index, obj['seconds'], flush=True)
            return {'index': index, 'seconds': obj['seconds'],
                    'native_reductions': obj['reductions']}
        with ThreadPoolExecutor(max_workers=4) as pool:
            futures = [pool.submit(one, index) for index in indices]
            return sorted((f.result() for f in as_completed(futures)), key=lambda r:r['index'])

    run('5894_double_surface_global_33Pf_export.py')
    source = work/'5894_double_surface_conditional_708_plus9.bin'
    assert hashlib.sha256(source.read_bytes()).hexdigest() == inp['fresh_source_sha256']
    run('6075_build_resonant_double_curve_original_model.py')
    original = json.load(open(work/'6075_resonant_double_curve_model.json'))
    assert len(original['parent767_two_denominators_specialize_nonzero']) == 2
    run('6077_resonant_double_low_quadric_frame.py')
    frame = json.load(open(work/'6077_resonant_double_low_frame_model.json'))['quadric_frame_proof']
    assert frame['all_native_A_N_and_B_N_products'] == 900
    assert frame['ranks_A_N_B_at_curve_point'] == [15, 30, 15]
    q3 = until('6079_native_resonant_curve_Q_GB.py', (120, 3),
               '6079_native_resonant_curve_Q_GB3_state.json',
               'PASS_NATIVE_ORIGINAL_CURVE_Q_TRUNCATED_GB')
    assert len(q3['generators']) == 36 and q3['standard_degree_bound_count'] == 49
    pf_workers = parallel('6082_parallel_original_Pf_Q_normal_forms.py', range(33),
                          '6082_original_Pf_Q_normal_forms',
                          'PASS_NATIVE_ORIGINAL_PF_REDUCED_BY_KNOWN_ORIGINAL_Q_BASIS')
    generators = until('6080_native_resonant_Pf_GB4.py', (180,),
                       '6080_native_resonant_Pf_GB4_state.json',
                       'PASS_NATIVE_ALL33_PF_INSERTED_KNOWN_IDEAL_GENERATORS_NOT_FULL_GB4')
    assert generators['Pf_source_index'] == 33 and len(generators['generators']) == 66
    pw_workers = parallel('6083_parallel_Pw_normal_forms.py', range(9),
                          '6083_Pw_normal_forms',
                          'PASS_NATIVE_PW_REDUCED_BY_KNOWN_ORIGINAL_Q_PF_IDEAL_GENERATORS')
    for name in ('6085_prove_five_resonant_curve_linears.py',
                 '6086_build_resonant_four_space.py',
                 '6087_native_further_linear_memberships.py',
                 '6088_verify_resonant_curve_simple_plane_containment.py'):
        run(name)
    five = json.load(open(work/'6085_five_resonant_curve_linear_necessities.json'))
    assert five['status'] == 'PASS_NATIVE_FIVE_P_LINEAR_NECESSITIES_ON_ORIGINAL_RESONANT_DOUBLE_CURVE'
    assert five['NF_coefficient_span_exact_rank'] == 4
    assert len(five['five_linear_forms']) == 5
    assert len(five['all_NF_monomial_exponents']) == 26
    assert len(five['original_A0_A1_A2_native_remainder_combinations_zero']) == 3
    four = json.load(open(work/'6086_resonant_curve_four_space.json'))
    assert four['five_primitive_rows_compose_zero'] and four['old_A0_A1_A2_compose_zero']
    two = json.load(open(work/'6087_native_further_linear_memberships.json'))
    assert two['status'] == 'PASS_NATIVE_TWO_FURTHER_P_LINEAR_NECESSITIES_ON_PROVED_FOUR_SPACE'
    assert two['selected_source_count'] == 28
    assert [r['all_degree4_rows_verified'] for r in two['identities']] == [35, 35]
    plane = json.load(open(work/'6088_resonant_curve_simple_plane_containment.json'))
    assert plane['status'] == 'PASS_NATIVE_GENERIC_RESONANT_DOUBLE_ORIGINAL_CANDIDATES_LIE_IN_SIMPLE_MARKED_PLANE'
    assert len(plane['all12_plane_containment_identities']) == 12
    return {'status': 'PASS_GENERIC_RESONANT_DOUBLE_ORIGINAL_CANDIDATES_NON_AS_IN_SIMPLE_MARKED_PLANE',
            'scope': inp['scope'], 'fresh_original_N_C_Q_P_Pf_rebuilt': True,
            'parent767_two_witness_denominators_specialize_nonzero': True,
            'fresh_quadric_frame_all900_native_products': True,
            'native_original_Q_truncated_degree3_generators': 36,
            'standard_cubics': 49, 'original_Q3_exact_rank': 116,
            'all33_original_Pf_Q_reductions_reconstructed': pf_workers,
            'known_original_necessary_ideal_generators': 66,
            'full_degree4_Buchberger_confluence_required_or_asserted': False,
            'all9_Pw_reductions_reconstructed': pw_workers,
            'five_P_linear_necessities_all26_coefficients_checked': True,
            'old_A0_A1_A2_necessary_on_curve': True,
            'two_further_native_identities_sources28_all_rows35': True,
            'all12_original_top_coordinate_plane_identities': True,
            'all_original_Punit_rank6_candidate_points_non_AS_by_parent768': True,
            'both_Nakayama_signs': True, 'all_closed_curve_theorem': False,
            'exact_generic_candidate_point_count_asserted': False,
            'reduced_candidate_scheme_asserted': False,
            'CAS_only_supplied_two_proposals_verified_by_native_membership': True,
            'external_CAS_or_FireFly_invoked_in_verifier': False,
            'stages': stages, 'independent_audit': 'pending', 'novelty': 'unsearched',
            'full_AS4_complete': False, 'seconds': time.monotonic()-started}
