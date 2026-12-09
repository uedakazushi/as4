"""Fresh original-source proof on the explicit S-unit part of the curve.

Polynomial frames are untrusted input arrays. Their inverse identities and
the full original-source membership certificates are checked independently.
"""
from pathlib import Path
import gzip, hashlib, json, subprocess, sys, time
from flint import fmpq_mpoly_ctx, fmpq_mpoly
from first_I_double_cubic_kplusone_closed_linears import verify_closed_linears


def verify_closed_curve_exclusion(root, inp, scratch):
    root, scratch = Path(root).resolve(), Path(scratch).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    parent_input = json.load(open(root/inp['closed_L_parent_input']))
    parent = verify_closed_linears(root, parent_input, scratch/'construction')
    assert parent['status'] == 'PASS_ALL_CLOSED_KPLUSONE_SUNIT_ORIGINAL_THREE_CONSTRUCTION_LINEARS'
    assert parent['reflection_source_linear'] == 'L2'
    native = scratch/'construction'/'parent'/'integer_native'
    work = scratch/'work'
    work.mkdir()
    for name in ('code', 'research_inputs', 'certificates', 'research'):
        (scratch/name).symlink_to(root/name, target_is_directory=True)
    for item in inp['archive_sources'] + inp['untrusted_frame_inputs']:
        data = (root/item['archive']).read_bytes()
        payload = gzip.decompress(data) if item['gzip'] else data
        assert hashlib.sha256(payload).hexdigest() == item['uncompressed_sha256']
        (work/item['scratch_name']).write_bytes(payload)
    stages = []

    def run(command, name, accept_failure=False):
        path = work/(name+'.log')
        with path.open('w') as log:
            process = subprocess.Popen(list(map(str, command)), cwd=scratch,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                       text=True)
            for line in process.stdout:
                log.write(line)
                log.flush()
                print(line.rstrip(), flush=True)
            code = process.wait()
        if not accept_failure:
            assert code == 0, ('FRESH_CLOSED_CURVE_STAGE_FAILED', name, code)
        stages.append({'stage': name, 'elapsed': time.monotonic()-started})
        return code, path

    def script(name, args=(), label=None):
        return run([sys.executable, work/name, *args], label or name)

    script('5894_double_surface_global_33Pf_export.py')
    source = work/'5894_double_surface_conditional_708_plus9.bin'
    assert hashlib.sha256(source.read_bytes()).hexdigest() == inp['fresh708_sha256']
    script('6075_build_resonant_double_curve_original_model.py')
    script('6127_audit_closed_three_linear_kernel_chart.py')
    chart = json.load(open(work/'6127_closed_three_linear_kernel_chart.json'))
    assert chart['curve_minor_is_S_unit'] and chart['all_nine_sheared_free_coordinates_are_k_times_w']
    assert chart['minor_before_curve_specialization'] == '8/3*k^3'
    script('6129_verify_global_frame_completions.py')
    frames = json.load(open(work/'6129_global_frame_completion_audit.json'))
    assert frames['native_inverse_products_checked'] == 194
    assert [r['all_closed_rank'] for r in frames['frames']] == [5, 2]
    pc = fmpq_mpoly_ctx.get(('k',))
    k = pc.gen(0)
    S = k*(k*k-1)*(k*k+1)*(k+2)*(2*k+1)

    def assert_S_unit(p):
        assert p
        while True:
            g = p.gcd(S)
            if g.total_degree() == 0:
                break
            p //= g
        assert p.total_degree() == 0, ('UNPROVED_CLOSED_COEFFICIENT_FACTOR', str(p))

    denominators, positive = [], []
    for index, item in enumerate(inp['five_membership_frames']):
        args = item.get('producer_args', [])
        script(item.get('producer_script', '6108_prepare_global_five_closed_membership.py'), args,
               'five_frame_input_'+str(index))
        matrix = work/(item['matrix_prefix']+'.bin')
        assert hashlib.sha256(matrix.read_bytes()).hexdigest() == item['matrix_sha256']
        proposal = work/('five_proposal_'+str(index)+'.txt')
        ds = []
        with proposal.open('w') as out:
            for a, path in enumerate(item['integer_witnesses']):
                obj = json.load(gzip.open(root/path, 'rt'))
                assert obj['target_key'] == 3000+a
                assert len(obj['cleared_residual_source_numerators']) == 456
                d = fmpq_mpoly(obj['common_denominator'], pc)
                assert d
                ds.append(d)
                for text in obj['cleared_residual_source_numerators']:
                    n = fmpq_mpoly(text, pc)
                    assert all(c.denominator == 1 for c in n.to_dict().values())
                    out.write('('+text+')/('+obj['common_denominator']+');\n')
        prefix = work/('five_positive_'+str(index))
        run([native, matrix, proposal, prefix, '4'], 'all495_five_positive_'+str(index))
        result = json.load(open(str(prefix)+'.json'))
        assert result['status'] == 'PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
        assert (result['source_functions_per_target'], result['targets'], result['all_rows_checked']) == (456, 5, 495)
        assert [r['target_key'] for r in result['records']] == list(range(3000, 3005))
        positive.append(result)
        denominators.append(ds)
        if index == 0:
            bad = inp['negative_control']
            metadata = json.load(open(work/(item['matrix_prefix']+'.json')))
            assert bad['row'] not in metadata['minor_rows']
            payload = bytearray(matrix.read_bytes())
            assert payload[bad['byte_offset']] == 48+bad['old_digit']
            payload[bad['byte_offset']] = 48+bad['new_digit']
            corrupted = work/'five_corrupted_unselected.bin'
            corrupted.write_bytes(payload)
            code, log = run([native, corrupted, proposal, work/'five_negative', '4'],
                            'all495_actual_unselected_row_negative', accept_failure=True)
            assert code != 0
            assert 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(bad['row']) in log.read_text()
    assert len(denominators) >= 2
    gcds = list(denominators[0])
    for ds in denominators[1:]:
        gcds = [g.gcd(d) for g, d in zip(gcds, ds)]
    for g in gcds:
        assert_S_unit(g)
    # Restrict the original fifteen quadrics, not a merely generic low frame.
    original = json.load(open(work/'6075_resonant_double_curve_model.json'))
    five = json.load(open(work/'6106_global_five_frame_field_membership.json'))
    old = fmpq_mpoly_ctx.get(tuple('w'+str(i) for i in range(9))+('k',))
    new = fmpq_mpoly_ctx.get(tuple('z'+str(i) for i in range(4))+('k',))
    Z, K, zero = new.gens()[:4], new.gen(4), new.constant(0)

    def embed(p):
        return new.from_dict({(0,)*4+tuple(map(int, e)):c for e, c in p.to_dict().items()})

    images = [sum((embed(fmpq_mpoly(t, pc))*z for t, z in zip(row, Z)), zero)
              for row in five['global_four_kernel_matrix']]

    def content(p):
        groups = {}
        for ex, c in p.to_dict().items():
            groups.setdefault(tuple(map(int, ex[:4])), {})[(int(ex[4]),)] = c
        g = pc.constant(0)
        for dd in groups.values():
            g = g.gcd(pc.from_dict(dd))
        return g

    def primitive(p):
        import math
        if not p:
            return p
        p *= math.lcm(*(int(c.denominator) for c in p.to_dict().values()))
        return p/math.gcd(*(abs(int(c)) for c in p.to_dict().values()))

    Praw = fmpq_mpoly(original['P'], old).compose(*(images+[K]))
    assert Praw
    Pcontent = content(Praw)
    assert_S_unit(Pcontent)
    P = primitive(Praw//embed(Pcontent))
    removals = []

    def restrict(text):
        p = fmpq_mpoly(text, old).compose(*(images+[K]))
        if not p:
            removals.append({'content': '0', 'removed_unit': '1',
                             'retained_nonunit_content': '0'})
            return p
        g = content(p)
        assert_S_unit(g)
        removals.append({'content': str(g), 'removed_unit': str(g),
                         'retained_nonunit_content': '1'})
        return primitive(p//embed(g))

    Q = [restrict(t) for t in original['quadrics']]
    Phi = [restrict(t) for t in original['original_Pf33']]
    model = {'embedding_w9': list(map(str, images)), 'quadrics': list(map(str, Q)),
             'Pf33': list(map(str, Phi)), 'P': str(P),
             'original_P_pullback_content': str(Pcontent), 'S': str(S),
             'allowed_units': str(S*Pcontent), 'source_content_removals': removals}
    (work/'6110_global_four_space.json').write_text(json.dumps(model, indent=2)+'\n')
    for args, label in [([], 'two_further_frame0'),
                        (['37', '1013', 'work/6114_global_two_cover0'], 'two_further_frame1'),
                        (['409', '1009', 'work/6114_global_two_cover1'], 'two_further_frame2')]:
        script('6112_verify_global_two_memberships.py', args, label)
    script('6115_verify_global_closed_plane_containment.py')
    plane = json.load(open(work/'6115_global_closed_plane_reduction.json'))
    assert len(plane['all12_plane_containment_identities']) == 12
    assert plane['Pcontent_and_all_source_removed_factors_are_S_units']
    assert plane['two_additional_linear_three_frame_denominator_gcds'] == ['k - 1', 'k - 1']
    for entry in plane['all_plane_coordinate_denominators_S_units']:
        assert_S_unit(fmpq_mpoly(entry, pc))
    return {'status': 'PASS_ALL_CLOSED_KPLUSONE_SUNIT_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS',
            'scope': inp['scope'], 'fresh_closed_three_L_source': parent,
            'fresh_original708_source_sha256': inp['fresh708_sha256'],
            'closed_three_L_kernel_minor': chart['curve_minor'],
            'untrusted_frames_native_inverse_products': 194,
            'original_five_memberships_both_all495_rows': positive,
            'same_proposal_actual_unselected_row_corruption_rejected': True,
            'five_all_frame_denominator_gcds': list(map(str, gcds)),
            'five_denominator_gcds_all_S_units': True,
            'original15_quadrics_used_for_closed_four_space': True,
            'all_removed_source_and_P_contents_S_units': True,
            'two_further_linears_three_frames_all35_rows': True,
            'two_further_denominator_gcds': ['k - 1', 'k - 1'],
            'entire_polynomial_kernels_at_every_closed_coefficient': True,
            'all12_original_top_plane_identities': True,
            'parent768_closed_plane_exclusion_applies': True,
            'both_Nakayama_signs': True, 'outside_S_classified': False,
            'exact_candidate_count_or_reduced_scheme_asserted': False,
            'generic_Groebner_PASS_states_imported': False,
            'external_CAS_or_FireFly_invoked': False,
            'stages': stages, 'independent_audit': 'pending', 'novelty': 'unsearched',
            'full_AS4_complete': False, 'seconds': time.monotonic()-started}
