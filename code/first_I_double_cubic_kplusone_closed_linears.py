"""Closed coefficient cover for the three original construction linears.

The parent fresh-source function is called directly, without rewriting its
certificate. Two fixed univariate integer witnesses are checked on every row.
"""
from pathlib import Path
import gzip, hashlib, json, subprocess, sys, time, struct
from flint import fmpq_mpoly_ctx, fmpq_mpoly
from first_I_double_cubic_generic_necessity import verify_generic_double_necessity, flint_flags


def subset_raw(source, destination, selection):
    data = Path(source).read_bytes()
    magic, n, nr, nt = struct.unpack_from('<IIII', data)
    assert (magic, n, nr, nt) == (0x41533447, 300, 494, 2)
    keys = list(struct.unpack_from('<'+'I'*(n+nt), data, 16))
    chosen, minor = selection['source_keys'], selection['minor_rows']
    assert len(chosen) == len(set(chosen)) == len(minor) == len(set(minor)) == 293
    assert selection['target_keys'] == keys[n:] == [1666, 1667]
    wanted = set(chosen+keys[n:])
    pos, records = 16+4*(n+nt)+8*n, {}
    for key in keys:
        start = pos
        count = struct.unpack_from('<I', data, pos)[0]
        pos += 4
        for _ in range(count):
            pos += 8
            terms = struct.unpack_from('<I', data, pos)[0]
            pos += 4
            for _ in range(terms):
                _, length = struct.unpack_from('<II', data, pos)
                pos += 8+length
        if key in wanted:
            records[key] = data[start:pos]
    assert pos == len(data) and len(records) == 295
    with Path(destination).open('wb') as out:
        out.write(struct.pack('<IIII', magic, 293, 494, 2))
        out.write(struct.pack('<'+'I'*295, *(chosen+keys[n:])))
        out.write(struct.pack('<'+'Q'*293, *minor))
        for key in chosen+keys[n:]:
            out.write(records[key])


def verify_closed_linears(root, inp, scratch):
    root, scratch = Path(root).resolve(), Path(scratch).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    parent_input = json.load(open(root/inp['parent_input']))
    parent = scratch/'parent'
    original = verify_generic_double_necessity(root, parent_input, parent,
                                               reuse_completed=True, threads=3)
    assert original['status'] == 'PASS_GEOMETRIC_GENERIC_DOUBLE_ROOT_ORIGINAL_THREE_LINEAR_NECESSITY'
    selection = json.load(open(root/inp['selection']))
    raw, matrix = scratch/'raw293.bin', scratch/'curve293.bin'
    subset_raw(parent/'fresh_basis300.bin', raw, selection)
    assert hashlib.sha256(raw.read_bytes()).hexdigest() == inp['raw293_sha256']

    def run(command, name, expected=0):
        log = scratch/(name+'.txt')
        with log.open('w') as stream:
            process = subprocess.Popen(list(map(str, command)), cwd=root,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                       text=True)
            for line in process.stdout:
                stream.write(line)
                stream.flush()
                print(line.rstrip(), flush=True)
            code = process.wait()
        if expected == 0:
            assert code == 0, ('FRESH_CLOSED_L_STAGE_FAILED', name, code)
        return code, log

    binary = scratch/'specialize_curve'
    run(['g++', '-std=c++17', '-O2', root/inp['specializer_source'],
         *flint_flags(root), '-o', binary], 'specializer_compile')
    run([binary, raw, matrix, scratch/'specialization.json'], 'curve_specialization')
    assert hashlib.sha256(matrix.read_bytes()).hexdigest() == inp['univariate293_sha256']
    specialization = json.load(open(scratch/'specialization.json'))
    assert specialization['status'] == 'PASS_EXACT_UNIVARIATE_CURVE_SUBSTITUTION_ALL494_ROWS'
    assert specialization['common_k_clearer'] == 21
    assert len(specialization['columns']) == 295
    pc = fmpq_mpoly_ctx.get(('k',))
    oldpc = fmpq_mpoly_ctx.get(('k', 'tau'))
    hc = fmpq_mpoly_ctx.get(('k', 'v', 'd'))
    k = pc.gen(0)
    old_denominators, new_denominators = [], []
    proposal = scratch/'proposals_from_integer_literals.txt'
    with proposal.open('w') as stream:
        for index, path in enumerate(inp['integer_witnesses']):
            obj = json.load(gzip.open(root/path, 'rt'))
            assert obj['target_key'] == [1666, 1667][index]
            assert len(obj['cleared_residual_source_numerators']) == 293
            denominator = fmpq_mpoly(obj['common_denominator'], pc)
            assert denominator
            new_denominators.append(denominator)
            for numerator in obj['cleared_residual_source_numerators']:
                poly = fmpq_mpoly(numerator, pc)
                assert all(c.denominator == 1 for c in poly.to_dict().values())
                stream.write('('+numerator+')/('+obj['common_denominator']+');\n')
            previous = json.load(gzip.open(root/parent_input['integer_literals'][index], 'rt'))
            p = fmpq_mpoly(previous['common_denominator'], oldpc)
            degree = max(int(e[1]) for e in p.to_dict())
            homogeneous = hc.from_dict({(int(e[0]), int(e[1]), degree-int(e[1])):c
                                        for e, c in p.to_dict().items()})
            specialized = homogeneous.compose(k, (k+1)**2, k)
            assert specialized
            old_denominators.append(specialized)
    positive = scratch/'positive'
    run([parent/'integer_native', matrix, proposal, positive, '4'], 'all494_positive')
    proof = json.load(open(str(positive)+'.json'))
    assert proof['status'] == 'PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
    assert proof['source_functions_per_target'] == 293 and proof['all_rows_checked'] == 494
    assert [r['target_key'] for r in proof['records']] == [1666, 1667]
    bad = inp['negative_control']
    payload = bytearray(matrix.read_bytes())
    assert bad['monomial_row'] not in selection['minor_rows']
    assert bad['column_key'] == 1666 and payload[bad['byte_offset']] == 48+bad['old_digit']
    payload[bad['byte_offset']] = 48+bad['new_digit']
    negative = scratch/'corrupted.bin'
    negative.write_bytes(payload)
    code, log = run([parent/'integer_native', negative, proposal, scratch/'negative', '4'],
                    'unselected_target_negative', expected=1)
    assert code != 0
    assert 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(bad['monomial_row']) in log.read_text()
    expected = [(k-1)*(2*k+1)*(k*k+1)*(k+1)**2, k*k*(k-1)*(2*k+1)]
    gcds = []
    for old, new, target in zip(old_denominators, new_denominators, expected):
        g = old.gcd(new)
        assert (old//g)*g == old and (new//g)*g == new
        assert (old//g).gcd(new//g).total_degree() == 0
        assert g/g.leading_coefficient() == target/target.leading_coefficient()
        gcds.append(g)
    # The freshly rebuilt original source verifies L2(y,x,t,Jv)=L0/2.
    reflected = pc.from_dict({(int(gcds[1].degrees()[0])-int(e[0]),):c
                              for e, c in gcds[1].to_dict().items()})
    product = k*(k+1)*(k+2)*(2*k+1)*gcds[0]*gcds[1]*reflected
    _, factors = product.factor()
    radical = pc.constant(1)
    for factor, _ in factors:
        radical *= factor
    unit = k*(k*k-1)*(k*k+1)*(k+2)*(2*k+1)
    assert pc.from_dict({(8-int(e[0]),):c for e,c in unit.to_dict().items()}) == -unit
    assert radical/radical.leading_coefficient() == unit/unit.leading_coefficient()
    return {'status': 'PASS_ALL_CLOSED_KPLUSONE_SUNIT_ORIGINAL_THREE_CONSTRUCTION_LINEARS',
            'scope': inp['scope'], 'fresh_original_source_prefix_parent': original,
            'all295_raw_column_records_from_fresh_verified_parent_basis300': True,
            'raw293_sha256': inp['raw293_sha256'],
            'univariate293_sha256': inp['univariate293_sha256'],
            'exact_curve_substitution_common_k_power': 21,
            'column_removals_only_k_powers_and_nonzero_integer_units': True,
            'both_target_integer_identities_all494_rows': proof,
            'unselected_target_row_corruption_rejected': True,
            'closed_cover_gcds': list(map(str, gcds)),
            'all_three_L_unit_radical': str(unit),
            'old_new_cofactor_gcds_constant': True,
            'L0_from_original_parent_J_and_k_inverse': True,
            'reflection_source_linear': 'L2',
            'reflection_identity': 'L2(y,x,t,Jv)=L0(x,y,t,v)/2',
            'all_closed_coefficients_on_displayed_open': True,
            'original_Punit_rank6_scheme_three_L_necessary': True,
            'closed_AS_exclusion_asserted': False,
            'outside_displayed_unit_open_classified': False,
            'FireFly_or_external_CAS_invoked': False,
            'independent_audit': 'pending', 'novelty': 'unsearched',
            'full_AS4_complete': False, 'seconds': time.monotonic()-started}
