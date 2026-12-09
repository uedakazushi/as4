#!/usr/bin/env python3
"""Exact A0=>A1,A2 on the cyclotomic curve, and fixed-G6 recognition.

Uses the proved G41 membership lemma of FIRST_I_CYCLOTOMIC_A0.tex; the
separate A0 verifier replays that lemma from original quadrics. This verifier
performs only positive divisions of its pullbacks and checks the fixed frame.
"""
import argparse
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import time

from first_I_cyclotomic_field import CF, ZERO, ONE, fold, parse_w
from diagnose_first_I_A0_root import prepare
from verify_first_I_cyclotomic_A0 import archive, sha

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/first_I_cyclotomic_exclusion.json'
FREE = [0, 1, 2, 3, 4, 5, 6, 8]
PRIORITY = [1, 5, 7, 6, 2, 4, 0, 3]


def multiply(a, b):
    out = {}
    for m, c in a.items():
        for e, d in b.items():
            at = tuple(x+y for x, y in zip(m, e))
            out[at] = out.get(at, ZERO)+c*d
    return {m: c for m, c in out.items() if c}


class Pullback:
    def __init__(self, a0):
        assert a0[7] == fold('12*k*(k-1)') and a0[7]
        inverse = a0[7].inverse()
        linear = {tuple(int(j == h) for j in range(8)): -a0[i]*inverse
                  for h, i in enumerate(FREE) if a0[i]}
        self.powers = [{(0,)*8: ONE}, linear]
        for _ in range(2, 5):
            self.powers.append(multiply(self.powers[-1], linear))

    def apply(self, polynomial):
        out = {}
        for m, c in polynomial.items():
            ex = tuple(m[i] for i in FREE)
            for e, d in self.powers[m[7]].items():
                at = tuple(x+y for x, y in zip(ex, e))
                out[at] = out.get(at, ZERO)+c*d
        return {m: c for m, c in out.items() if c}


class PositiveDivision:
    def __init__(self):
        self.G, self.LM, self.rules = [], [], {}
        self.monomials = {
            d: sorted((tuple(ix.count(j) for j in range(8))
                       for ix in itertools.combinations_with_replacement(range(8), d)),
                      key=self.key, reverse=True) for d in (2, 3, 4)}

    @staticmethod
    def key(e):
        return sum(e), tuple(-e[j] for j in reversed(PRIORITY))

    def reduce(self, f):
        f = {m: c for m, c in f.items() if c}
        if not f:
            return {}
        degrees = {sum(m) for m in f}
        assert len(degrees) == 1
        remainder = {}
        for m in self.monomials[next(iter(degrees))]:
            c = f.pop(m, ZERO)
            if not c:
                continue
            if m not in self.rules:
                remainder[m] = c
                continue
            for at, co in self.rules[m]:
                f[at] = f.get(at, ZERO)+c*co
        assert not f
        return remainder

    def insert(self, g):
        f = self.reduce(g)
        if not f:
            return
        lm = max(f, key=self.key)
        inverse = f[lm].inverse()
        f = {m: c*inverse for m, c in f.items()}
        assert f[lm] == ONE
        assert all(sum(m) == sum(lm) for m in f)
        self.G.append(f)
        self.LM.append(lm)
        for d in range(sum(lm), 5):
            for m in self.monomials[d]:
                if m in self.rules or not all(a <= b for a, b in zip(lm, m)):
                    continue
                shift = tuple(b-a for a, b in zip(lm, m))
                self.rules[m] = [(tuple(x+y for x, y in zip(e, shift)), -c)
                                 for e, c in f.items() if e != lm]
        print('INSERT positive pullback reducer', len(self.G), 'degree', sum(lm), flush=True)


def fixed_frame(linear_rows, cert):
    path = ROOT/cert['fixed_G6_archive']
    raw = gzip.decompress(path.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == cert['fixed_G6_uncompressed_sha256']
    model = json.loads(raw)
    assert model['free_indices'] == [0, 1, 3, 6, 7, 8]
    assert model['pivot_indices'] == [2, 4, 5] and model['common_D'] == 'k'
    matrix = []
    for text in model['images']:
        row = [ZERO]*6
        for m, c in parse_w(text.replace('v', 'w')).items():
            assert sum(m) == 1 and not any(m[6:])
            row[m.index(1)] = c
        matrix.append(row)
    assert len(matrix) == 9
    for j, index in enumerate(model['free_indices']):
        assert all(matrix[index][h] == (fold('k') if h == j else ZERO) for h in range(6))
    for row in linear_rows:
        for h in range(6):
            value = ZERO
            for c, image in zip(row, matrix):
                value = value+c*image[h]
            assert not value
    # The0,1,2 minor is triangular and nonzero over Q(omega)(tau).
    assert all(not linear_rows[i][j] for i in range(3) for j in range(3) if i != j)
    minor = linear_rows[0][0]*linear_rows[1][1]*linear_rows[2][2]
    assert minor and minor == fold('k^4*((k+5)*tau-6*k+6)^3')
    return minor.encode()


def verify(scratch):
    start = time.monotonic()
    cert = json.loads(CERTIFICATE.read_text())
    assert cert['status'] == 'EXACT_CYCLOTOMIC_GENERIC_ORIGINAL_AS_EXCLUSION_VIA_FIXED_G6'
    assert cert['pinned_inputs'] == {p: sha(ROOT/p) for p in cert['pinned_inputs']}
    spec = prepare(scratch)
    candidate = archive(spec, 4)
    linear = json.loads((scratch/'work/5900_conditional_parameter_module.json').read_text())
    rows = [[fold(text) for text in row['linear_coefficients']] for row in linear['targets']]
    assert len(rows) == 3 and all(len(row) == 9 for row in rows)
    assert linear['targets'][0] == spec['A0']
    pullback = Pullback(rows[0])
    def linear_polynomial(row):
        return {tuple(int(j == h) for j in range(9)): c for h, c in enumerate(row) if c}
    assert not pullback.apply(linear_polynomial(rows[0]))
    polynomials = [pullback.apply({tuple(m): fold(text) for m, text in g})
                   for g in candidate['generators']]
    assert len(polynomials) == 41 and all(polynomials)
    division = PositiveDivision()
    polynomials.sort(key=lambda g: (sum(next(iter(g))),
                                    tuple(-v for v in division.key(max(g, key=division.key))[1])))
    for polynomial in polynomials:
        division.insert(polynomial)
    counts = [sum(sum(lm) == d for lm in division.LM) for d in (2, 3, 4)]
    assert counts == [15, 19, 1]
    model = json.loads((scratch/'work/5889_double_surface_conditional_model.json').read_text())
    p = pullback.apply(parse_w(model['P']))
    assert p
    markers = [
        ['-k*(k+5)', '3*(k-1)', '0', '2*(k-1)*(k-2)',
         '4*(5*k+4)', '-8*(k+2)', '-2*(11*k+1)', '-2*k*(k-1)'],
        ['-k*(k+2)*(k+3)', '0', '3*(k-1)', '(k-1)*(2*k^2+2*k-3)',
         '4*(5*k^2+10*k+3)', '-2*(4*k^2+17*k+3)', '-4*k*(7*k+5)', '-2*k^2*(k-1)']]
    scale = fold('k*((k+5)*tau-6*k+6)')*fold('3*(k-1)').inverse()
    assert scale
    for row, coefficients in zip(rows[1:], markers):
        actual = pullback.apply(linear_polynomial(row))
        for h, text in enumerate(coefficients):
            m = tuple(int(j == h) for j in range(8))
            assert actual.get(m, ZERO) == scale*fold(text)
    for i, row in enumerate(rows[1:], 1):
        target = multiply(p, pullback.apply(linear_polynomial(row)))
        assert target and not division.reduce(target), ('PAi membership', i)
        print('PASS exact PA'+str(i)+' in original quadratic ideal on A0 kernel', flush=True)
    minor = fixed_frame(rows, cert)
    print('PASS exact fixed-G6 kernel recognition; existing closed fixed-six theorem excludes AS, generic tau', flush=True)
    report = {'status': cert['status'], 'seconds': time.monotonic()-start,
              'G41_membership_used_as_proved_dependency': 'FIRST_I_CYCLOTOMIC_A0.tex; separate verifier replays all65 gates and4 positive quartic identities',
              'positive_pullback_reducers_by_degree': counts,
              'PA1_PA2_remainders': [0, 0],
              'all16_normalized_marker_coefficients_checked': True,
              'fixed_G6_all18_kernel_coefficients_zero': True,
              'fixed_G6_six_free_rows_equal_k_times_identity': True,
              'additional_three_row_minor_012': minor,
              'all_closed_tau_or_four_point_count_asserted': False}
    (scratch/'cyclotomic_exclusion_report.json').write_text(json.dumps(report, indent=2)+'\n')
    return report

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_cyclotomic_exclusion_verify')
    args = parser.parse_args()
    verify(args.scratch.resolve())
