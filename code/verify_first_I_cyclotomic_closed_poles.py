#!/usr/bin/env python3
"""Exclude all closed first-I coefficients on the18/32 weight-pole factors.

No finite-field rank upper bound is used. Exact residue-field irreducibility
makes four positive Q-rank tests field-uniform; every parameter inverse in
the positive membership calculations is checked coprime to both pole factors.
"""
import argparse
import itertools
import json
import math
import os
from pathlib import Path
import runpy
import time

from flint import fmpz_poly, nmod_mat, nmod_poly
import cyclotomic_polynomial as P
from first_I_cyclotomic_field import CF, Division, ZERO, ONE, fold, parse_w, decode_fraction
from first_I_unit_lift_probe import generate
from diagnose_first_I_A0_root import prepare
from verify_first_I_cyclotomic_A0 import archive, sources, sha
from verify_first_I_cyclotomic_exclusion import verify as verify_positive_pullbacks

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/first_I_cyclotomic_closed_poles.json'


def norm_numerator(c):
    return c.u*c.u-c.u*c.v+c.v*c.v


def extra_source(scratch, subset):
    original = Path.cwd()
    try:
        os.chdir(scratch)
        model = runpy.run_path('work/5889_build_double_surface_global_split_model.py')
        model['descend'].__globals__['z'] = model['cx'].constant(0)
        polynomial = model['descend'](model['pf'](tuple(subset)))
        polynomial = polynomial.compose(*(model['images']+list(model['wc'].gens()[9:])))
    finally:
        os.chdir(original)
    clear = math.lcm(*(int(c.denominator) for c in polynomial.coeffs()))
    return parse_w(str(clear*polynomial))


def irreducible_modp(coefficients, prime):
    f = nmod_poly(coefficients, prime)
    d = f.degree()
    assert d in (9, 16) and f[d] == 1
    x = nmod_poly([0, 1], prime)
    power = x
    # Rabin criterion: the only prime divisors of9 and16 are3 and2.
    at = d//(3 if d == 9 else 2)
    for j in range(1, d+1):
        power = pow(power, prime, f)
        if j == at:
            assert (power-x).gcd(f).degree() == 0
    assert power == x


def verify(scratch):
    start = time.monotonic()
    cert = json.loads(CERTIFICATE.read_text())
    assert cert['status'] == 'EXACT_ALL_CLOSED_CYCLOTOMIC_WEIGHT_POLE_AS_EXCLUSION'
    assert cert['pinned_inputs'] == {p: sha(ROOT/p) for p in cert['pinned_inputs']}
    factors = {int(d): fmpz_poly(data['polynomial']) for d, data in cert['factors'].items()}
    assert set(factors) == {18, 32}
    for d, f in factors.items():
        assert f.degree() == d and f.gcd(f.derivative()).degree() == 0
    assert factors[18].gcd(factors[32]).degree() == 0
    boundary = factors[18]*factors[32]
    relative = {}
    for d, data in cert['factors'].items():
        f = factors[int(d)]
        fs = [[CF.decode(c) for c in encoded] for encoded in data['relative_factors']]
        assert len(fs) == 2 and all(len(h) == int(d)//2+1 and h[-1] == ONE for h in fs)
        assert P.conjugate(fs[0]) == fs[1]
        assert P.scale(P.multiply(*fs), P.scalar(int(data['norm_constant']))) == P.from_rational_polynomial(f)
        witness = data['irreducibility']
        prime, omega = witness['prime'], witness['omega']
        assert (omega*omega+omega+1) % prime == 0
        coefficients = [P.evaluate_modp([c], omega, 0, prime) for c in fs[0]]
        assert coefficients == witness['coefficients']
        irreducible_modp(coefficients, prime)
        relative[int(d)] = fs
    old_weights = json.loads((ROOT/'certificates/first_I_cyclotomic_A0.json').read_text())['weights']
    common = fmpz_poly([1])
    for encoded in old_weights:
        den = CF.decode(encoded).d
        common = common*(den//common.gcd(den))
    common = common//common.content()
    assert common.degree() == 53
    unit_model = generate(scratch/'S21_input')
    residual = common
    for text in unit_model['S21_factors']:
        n = norm_numerator(fold(text))
        n = n//n.content()
        if n.degree() < 1:
            continue
        while True:
            g = residual.gcd(n)
            if g.degree() < 1:
                break
            quotient = residual//g
            assert quotient*g == residual
            residual = quotient
    assert residual == boundary
    for text in unit_model['S21_factors']:
        c = fold(text)
        assert norm_numerator(c).gcd(boundary).degree() == 0
    print('PASS exact factors, four residue fields and all S21 units', flush=True)
    # This observer changes no arithmetic: it records the actual values sent
    # to inversion in the following fresh positive proofs.
    original_inverse = CF.inverse
    inversion_count = 0
    inverse_values = []
    def checked_inverse(c):
        nonlocal inversion_count
        assert norm_numerator(c).gcd(boundary).degree() == 0, 'nonunit numerator at closed poles'
        assert c.d.gcd(boundary).degree() == 0, 'nonunit denominator at closed poles'
        inversion_count += 1
        inverse_values.append(c.encode())
        return original_inverse(c)
    CF.inverse = checked_inverse
    try:
        spec = prepare(scratch/'source')
        candidate, literal = archive(spec, 4), archive(spec, 7)
        engine = Division(candidate)
        for g in engine.G:
            assert all(c.d.gcd(boundary).degree() == 0 for c in g.values())
        model = json.loads((scratch/'source/work/5889_double_surface_conditional_model.json').read_text())
        export = json.loads((scratch/'source/work/5894_double_surface_conditional_source_report.json').read_text())
        contents = ([model['embedding_common_denominator']]+model['parameter_contents']
                    +export['extra_parameter_contents'])
        assert len(contents) == 50 and all(norm_numerator(fold(s)).gcd(boundary).degree() == 0 for s in contents)
        quadrics = [parse_w(s) for s in model['quadrics']]
        for q in quadrics:
            assert not engine.reduce(q)
        gates = 15
        for i in range(37):
            for j in range(i):
                lcm = tuple(max(a, b) for a, b in zip(engine.LM[i], engine.LM[j]))
                if sum(lcm) <= 3 and any(min(a, b) for a, b in zip(engine.LM[i], engine.LM[j])):
                    assert not engine.reduce(engine.spair(i, j))
                    gates += 1
        assert gates == 65 and len([m for m in engine.monomials[3] if m not in engine.rules]) == 48
        # Every relative factor gets its own well-defined residue-field point.
        # Positive ranks at that point are lower bounds over that number field.
        rank_checks = []
        for d, fs in relative.items():
            tau = 284 if d == 18 else 60
            seen = set()
            for omega in (374, 634):
                vanishing = [i for i, f in enumerate(fs) if P.evaluate_modp(f, omega, tau, 1009) == 0]
                assert len(vanishing) == 1
                seen.add(vanishing[0])
                def value(c):
                    den = int(c.d(tau)) % 1009
                    assert den
                    return (int(c.u(tau))+omega*int(c.v(tau)))*pow(den, -1, 1009) % 1009
                rank2 = nmod_mat([[value(q.get(m, ZERO)) for m in engine.monomials[2]]
                                 for q in quadrics], 1009).rank()
                cubic_rows = []
                for q in quadrics:
                    for v in range(9):
                        shift = tuple(int(j == v) for j in range(9))
                        row = {engine.add(m, shift): c for m, c in q.items()}
                        cubic_rows.append([value(row.get(m, ZERO)) for m in engine.monomials[3]])
                rank3 = nmod_mat(cubic_rows, 1009).rank()
                assert (rank2, rank3) == (15, 117)
                rank_checks.append([d, vanishing[0], omega, tau, rank2, rank3])
            assert seen == {0, 1}
        print('PASS65 cubic gates and positive ranks in all four number fields', flush=True)
        assert len(literal['completed_relations']) == 4
        C = []
        for i, record in enumerate(literal['completed_relations']):
            cs = [decode_fraction(c) for c in record['quartic_coefficients']]
            assert all(c.d.gcd(boundary).degree() == 0 for c in cs)
            difference = {}
            for j, c in enumerate(cs):
                for m, co in engine.G[37+j].items():
                    difference[m] = difference.get(m, ZERO)+c*co
            for j, shift, data in record['lower_generator_coefficients']:
                assert 0 <= j < 37 and len(shift) == 9 and min(shift) >= 0
                assert sum(shift)+sum(engine.LM[j]) == 4
                co = decode_fraction(data)
                assert co.d.gcd(boundary).degree() == 0
                for m, c in engine.G[j].items():
                    at = engine.add(m, tuple(shift))
                    difference[at] = difference.get(at, ZERO)-co*c
            assert not any(difference.values()), ('positive quartic identity', i)
            C.append(cs)
        determinant = ZERO
        for perm in itertools.permutations(range(4)):
            term = ONE
            for i, j in enumerate(perm):
                term = term*C[i][j]
            determinant = (determinant-term if sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4)) % 2
                           else determinant+term)
        assert norm_numerator(determinant).gcd(boundary).degree() == 0
        assert determinant.d.gcd(boundary).degree() == 0
        print('PASS four all495-row identities; quartic matrix invertible on both factors', flush=True)
        pfaffians, target = sources(scratch/'source', spec)
        pfaffians.append(extra_source(scratch/'source', [0, 1, 2, 3, 5, 6, 7, 9]))
        assert len(pfaffians) == 35
        remainders = []
        for j, p in enumerate(pfaffians):
            remainders.append(engine.reduce(p))
            print('REDUCED fresh original Pfaffian', j, flush=True)
        target_nf = engine.reduce(target)
        standard = [m for m in engine.monomials[4] if m not in engine.rules]
        assert len(standard) == 62 and target_nf
        for d, data in cert['witnesses'].items():
            weights = [CF.decode(c) for c in data['weights']]
            assert len(weights) == 34
            assert all(h.d.gcd(factors[int(d)]).degree() == 0 for h in weights)
            extra = 34 if int(d) == 18 else 33
            chosen = remainders[:33]+[remainders[extra]]
            for m in standard:
                total = ZERO
                for h, p in zip(weights, chosen):
                    total = total+h*p.get(m, ZERO)
                assert total == target_nf.get(m, ZERO), ('new closed A0 identity', d, m)
            print('PASS exact all62 A0 identity with regular coefficients on factor', d, flush=True)
        # Replays the actual35-reducer positive proof and fixed G6 recognition.
        # The observer above checks every scalar inverted by that algorithm.
        pullback = verify_positive_pullbacks(scratch/'positive_pullbacks')
        assert pullback['PA1_PA2_remainders'] == [0, 0]
        minor = CF.decode(pullback['additional_three_row_minor_012'])
        assert norm_numerator(minor).gcd(boundary).degree() == 0 and minor.d.gcd(boundary).degree() == 0
        domain = fold('k*tau*(k^2-1)*(tau-4)')
        assert norm_numerator(domain).gcd(boundary).degree() == 0
    finally:
        CF.inverse = original_inverse
    assert inversion_count >= 37
    (scratch/'actual_inverse_values.json').write_text(json.dumps(inverse_values, separators=(',', ':')))
    result = {'status': cert['status'], 'seconds': time.monotonic()-start,
              'factor_degrees': [18, 32], 'closed_coefficient_pairs': 100,
              'four_number_field_positive_ranks': rank_checks,
              'actual_scalar_inversions_checked': inversion_count,
              'all62_membership_identities': 2,
              'full_Q3_upper_bound_from_truncated_Buchberger': True,
              'all_G41_in_original_Q_ideal_on_closed_factors': True,
              'PA1_PA2_remainders': [0, 0], 'fixed_G6_recognized': True,
              'all_closed_cyclotomic_tau_asserted': False}
    (scratch/'closed_poles_report.json').write_text(json.dumps(result, indent=2)+'\n')
    print('PASS all100 closed coefficient pairs on the18/32 factors are NON-AS; other poles remain', flush=True)
    return result

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_cyclotomic_closed_poles_verify')
    args = parser.parse_args()
    verify(args.scratch.resolve())
