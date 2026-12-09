#!/usr/bin/env python3
"""Fresh characteristic-zero A0 proof on kappa^2+kappa+1=0, generic tau.

Rebuilds the original model and extra Pfaffian35. Checks cubic membership,
four positive quartic identities and all62 components of the A0 relation.
No finite-field rank upper bound or degree-four GB is used.
"""
import argparse
import gzip
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import runpy
import struct
import time

from flint import fmpq_mpoly, fmpz_poly, nmod_mat
from diagnose_first_I_A0_root import prepare
from first_I_cyclotomic_field import CF, Division, ZERO, ONE, fold, decode_fraction, parse_w

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/first_I_cyclotomic_A0.json'


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def archive(spec, index):
    item = spec['archive_sources'][index]
    raw = (ROOT/item['archive']).read_bytes()
    data = gzip.decompress(raw) if item['gzip'] else raw
    assert hashlib.sha256(data).hexdigest() == item['uncompressed_sha256']
    return json.loads(data)


def sources(scratch, spec):
    data = (scratch/'work/5894_double_surface_conditional_708_plus9.bin').read_bytes()
    assert hashlib.sha256(data).hexdigest() == spec['fresh_source_sha256']
    assert struct.unpack_from('<IIII', data, 0) == (0x4153344B, 0, 708, 9)
    position, columns = 16, []
    for index in range(717):
        key, cells = struct.unpack_from('<II', data, position)
        position += 8
        assert key == (index if index < 708 else 2000+index-708)
        polynomial = {}
        for _ in range(cells):
            word, terms = struct.unpack_from('<QI', data, position)
            position += 12
            m = tuple((word >> (4*j)) & 15 for j in range(9))
            assert sum(m) == 4 and word >> 36 == 0
            groups = [{}, {}]
            for _ in range(terms):
                ex, length = struct.unpack_from('<II', data, position)
                position += 8
                if index >= 675:
                    c = int(data[position:position+length])
                    a, b = ex & 255, ex >> 8
                    for j, sign in ([(0, 1)] if a % 3 == 0 else [(1, 1)] if a % 3 == 1 else [(0, -1), (1, -1)]):
                        groups[j][b] = groups[j].get(b, 0)+c*sign
                position += length
            if index >= 675:
                assert m not in polynomial
                polynomial[m] = CF(*(fmpz_poly([dd.get(b, 0) for b in range(max(dd, default=-1)+1)]) for dd in groups))
        if index >= 675:
            columns.append({m: c for m, c in polynomial.items() if c})
    assert position == len(data) and len(columns) == 42
    original_cwd = Path.cwd()
    try:
        os.chdir(scratch)
        model = runpy.run_path('work/5889_build_double_surface_global_split_model.py')
        # The old builder reuses its global z for two polynomial contexts.
        model['descend'].__globals__['z'] = model['cx'].constant(0)
        extra = model['descend'](model['pf']((0, 1, 2, 3, 5, 6, 7, 8)))
        extra = extra.compose(*(model['images']+list(model['wc'].gens()[9:])))
    finally:
        os.chdir(original_cwd)
    clear = math.lcm(*(int(c.denominator) for c in extra.coeffs()))
    extra_polynomial = parse_w(str(clear*extra))
    assert extra_polynomial
    pfaffians = columns[:33]+[extra_polynomial]
    target = {}
    for text, polynomial in zip(spec['A0']['linear_coefficients'], columns[33:]):
        coefficient = fold(text)
        for m, c in polynomial.items():
            target[m] = target.get(m, ZERO)+coefficient*c
    return pfaffians, {m: c for m, c in target.items() if c}


def scalar_value(c, prime=1009):
    den = int(c.d(3)) % prime
    assert den
    return (int(c.u(3))+374*int(c.v(3)))*pow(den, -1, prime) % prime


def verify(scratch):
    start = time.monotonic()
    cert = json.loads(CERTIFICATE.read_text())
    assert cert['status'] == 'EXACT_CYCLOTOMIC_GENERIC_A0_NECESSITY_WITH_34_ORIGINAL_PFAFFIANS'
    assert cert['pinned_inputs'] == {p: sha(ROOT/p) for p in cert['pinned_inputs']}
    spec = prepare(scratch)
    candidate, literal = archive(spec, 4), archive(spec, 7)
    assert literal['source_sha256'] == hashlib.sha256(
        json.dumps([candidate['variable_priority'], candidate['generators']]).encode()).hexdigest()
    engine = Division(candidate)
    model = json.loads((scratch/'work/5889_double_surface_conditional_model.json').read_text())
    report = json.loads((scratch/'work/5894_double_surface_conditional_source_report.json').read_text())
    contents = ([model['embedding_common_denominator']]+model['parameter_contents']
                +report['extra_parameter_contents'])
    assert len(contents) == 50 and all(fold(text) for text in contents)
    quadrics = [parse_w(text) for text in model['quadrics']]
    rank2 = nmod_mat([[scalar_value(q.get(m, ZERO)) for m in engine.monomials[2]]
                     for q in quadrics], 1009).rank()
    cubic_rows = []
    for q in quadrics:
        for j in range(9):
            shift = tuple(int(i == j) for i in range(9))
            p = {engine.add(m, shift): c for m, c in q.items()}
            cubic_rows.append([scalar_value(p.get(m, ZERO)) for m in engine.monomials[3]])
    rank3 = nmod_mat(cubic_rows, 1009).rank()
    assert (rank2, rank3) == (15, 117)
    assert len([m for m in engine.monomials[3] if m not in engine.rules]) == 48
    # Actual quadratic corruption must survive as a standard monomial.
    m = next(m for m in engine.monomials[2] if m not in engine.rules)
    damaged = quadrics[0].copy()
    damaged[m] = damaged.get(m, ZERO)+ONE
    remainder = engine.reduce(damaged)
    assert set(remainder) == {m} and remainder[m] == ONE
    gates = 0
    for q in quadrics:
        assert not engine.reduce(q)
        gates += 1
    for i in range(37):
        for j in range(i):
            lcm = tuple(max(a, b) for a, b in zip(engine.LM[i], engine.LM[j]))
            if sum(lcm) <= 3 and any(min(a, b) for a, b in zip(engine.LM[i], engine.LM[j])):
                assert not engine.reduce(engine.spair(i, j)), (i, j)
                gates += 1
    assert gates == 65
    print('PASS cyclotomic Q2/Q3 equality: 65 exact gates, ranks15/117', flush=True)
    scalar_rows = []
    assert len(literal['completed_relations']) == 4
    for index, record in enumerate(literal['completed_relations']):
        cs = [decode_fraction(c) for c in record['quartic_coefficients']]
        assert len(cs) == 4
        residual = {}
        for a, c in enumerate(cs):
            for m, co in engine.G[37+a].items():
                residual[m] = residual.get(m, ZERO)+c*co
        for j, shift, encoded in record['lower_generator_coefficients']:
            assert 0 <= j < 37 and min(shift) >= 0 and sum(shift)+sum(engine.LM[j]) == 4
            c = decode_fraction(encoded)
            for m, co in engine.G[j].items():
                ex = engine.add(m, tuple(shift))
                residual[ex] = residual.get(ex, ZERO)-c*co
        assert not any(residual.values()), ('quartic identity', index)
        scalar_rows.append([scalar_value(c) for c in cs])
        print('PASS exact positive quartic identity all495 rows', index, flush=True)
    assert int(nmod_mat(scalar_rows, 1009).det()) == 203
    pfaffians, target = sources(scratch, spec)
    standard = [m for m in engine.monomials[4] if m not in engine.rules]
    assert len(pfaffians) == 34 and len(standard) == 62
    weights = [CF.decode(data) for data in cert['weights']]
    assert len(weights) == 34 and not weights[32] and weights[33]
    reduced = []
    for j, p in enumerate(pfaffians):
        reduced.append(engine.reduce(p))
        print('REDUCED original Pfaffian', j, flush=True)
    target_nf = engine.reduce(target)
    assert target_nf
    for m in standard:
        total = ZERO
        for coefficient, p in zip(weights, reduced):
            total = total+coefficient*p.get(m, ZERO)
        assert total == target_nf.get(m, ZERO), ('A0 coefficient identity', m)
    assert set(target_nf).issubset(standard)
    assert all(set(p).issubset(standard) for p in reduced)
    print('PASS cyclotomic A0 necessity: all62 characteristic-zero coefficient identities; generic tau only', flush=True)
    output = {'status': cert['status'], 'seconds': time.monotonic()-start,
              'fresh_source_sha256': spec['fresh_source_sha256'],
              'nonvanishing_parameter_contents': 50, 'cubic_gates': gates,
              'quadric_ranks_mod1009_at_omega374_tau3': [rank2, rank3],
              'quartic_scalar_det_mod1009': 203,
              'positive_quartic_identities_all495': 4,
              'actual_quadratic_corruption_rejected': True,
              'extra_original_Pf_global_index': 35, 'extra_original_Pf_subset': [0, 1, 2, 3, 5, 6, 7, 8],
              'A0_identity_rows': 62, 'degree_four_GB_asserted': False,
              'all_closed_tau_or_AS_exclusion_asserted': False}
    (scratch/'cyclotomic_A0_report.json').write_text(json.dumps(output, indent=2)+'\n')
    return output

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_cyclotomic_A0_verify')
    args = parser.parse_args()
    verify(args.scratch.resolve())
