#!/usr/bin/env python3
"""Verify the coefficient-unit proof for all three first-I linears on S21.

Uses exact rational boundary jets, one exact highest-coefficient kernel and
two fresh Fp[tau] determinants. A full-degree reduction plus coprimality
proves characteristic-zero coprimality; no finite-point vanishing inference.
"""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess

from flint import fmpz_mpoly_ctx, fmpz_mpoly, fmpz_poly, fmpz_mat, nmod_mat, nmod_poly
from first_I_double_cubic_generic_necessity import flint_flags
from first_I_unit_lift_probe import generate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/first_I_all_closed_linears.json'


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def verify(scratch):
    certificate = json.loads(CERTIFICATE.read_text())
    assert certificate['status'] == 'EXACT_ALL_CLOSED_FIRST_I_LINEAR_NECESSITY_CERTIFICATE'
    assert certificate['prime'] == 1000000007
    assert (certificate['rows'], certificate['source_polynomials'],
            certificate['k_shift_bound']) == (90, 28, 43)
    assert certificate['pinned_inputs'] == {p: sha(ROOT/p) for p in certificate['pinned_inputs']}
    scratch.mkdir(parents=True, exist_ok=True)
    model = generate(scratch/'input')
    ctx = fmpz_mpoly_ctx.get(('k', 'tau'))
    k, tau = ctx.gens()
    polynomials = [fmpz_mpoly(text, ctx) for text in model['generators']]
    assert len(polynomials) == 28 and max(p.degrees()[0] for p in polynomials) == 46
    zero = fmpz_poly([])
    coefficients = []
    for polynomial in polynomials:
        groups = {}
        for (a, b), c in polynomial.to_dict().items():
            groups.setdefault(a, {})[b] = int(c)
        coefficients.append({a: fmpz_poly([row.get(b, 0) for b in range(max(row)+1)])
                             for a, row in groups.items()})
    factors = [fmpz_poly(row) for row in certificate['row_primitive_factors']]
    assert len(factors) == 90 and factors[0] == 1
    for r, factor in enumerate(factors):
        assert factor and factor(0) != 0 and factor(4) != 0
        assert int(factor.leading_coefficient()) % certificate['prime'] != 0
        for column in coefficients:
            for a in range(max(0, r-43), min(r, 46)+1):
                raw = column.get(a, zero)
                quotient = raw//factor
                assert quotient*factor == raw, (r, a)

    def entry(row, column):
        raw = coefficients[column % 28].get(row-column//28, zero)
        quotient = raw//factors[row]
        assert quotient*factors[row] == raw
        # Dividing by the monic rational factor leaves this integer polynomial.
        return quotient*int(factors[row].leading_coefficient())

    # Quotient of length3 at (k,tau)=(-1,0).
    for polynomial in polynomials:
        shifted = polynomial.compose(k-1, tau)
        assert all(a+b >= 2 for a, b in shifted.monoms())
        assert sum(int(c)*(-1)**a*4**b for (a,b),c in polynomial.to_dict().items()) == 0

    # A quotient of length at least195 at (1,4). In weighted degree<28,
    # only the generators themselves and k times them can contribute.
    jet = certificate['tau4_weighted_jet_witness']
    monomials = [(weight-2*b, b) for weight in (26,27) for b in range(14)]
    assert jet['active_monomials'] == [list(e) for e in monomials]
    assert jet['cutoff'] == 28 and jet['minimum_weight'] == 26
    index = {e: i for i, e in enumerate(monomials)}
    rows = []
    for polynomial in polynomials:
        data = polynomial.compose(k+1, tau+4).to_dict()
        assert all(a+2*b >= 26 for a, b in data)
        for shift in (0,1):
            row = [0]*28
            for (a,b), c in data.items():
                if (a+shift,b) in index:
                    row[index[(a+shift,b)]] = int(c)
            rows.append(row)
    kernel = jet['kernel']
    assert len(kernel) == 28 and all(len(row) == 13 for row in kernel)
    assert fmpz_mat(rows)*fmpz_mat(kernel) == fmpz_mat(56,13)
    chosen = jet['independence_rows']
    assert len(chosen) == len(set(chosen)) == 13
    minor = nmod_mat([[kernel[r][c] for c in range(13)] for r in chosen],
                     jet['independence_prime'])
    assert int(minor.det()) == jet['independence_det'] != 0
    assert sum(28-2*b for b in range(14))-15 == 195

    # A single integer kernel kills the possible top coefficient of det B0.
    degree = certificate['degree_witness']
    frame = certificate['frames'][degree['frame']]
    rw, cw = degree['row_weights'], degree['column_weights']
    assert len(rw) == len(cw) == 90
    assert sum(rw)+sum(cw)-1 == degree['upper_bound'] == frame['det_degree_mod']
    highest = []
    for row in range(90):
        values = []
        for col, source in enumerate(frame['columns']):
            polynomial = entry(row, source)
            assert not polynomial or polynomial.degree() <= rw[row]+cw[col]
            power = rw[row]+cw[col]
            values.append(int(polynomial[power]) if power >= 0 else 0)
        highest.append(values)
    v = degree['highest_coefficient_kernel']
    assert len(v) == 90 and any(v)
    assert fmpz_mat(highest)*fmpz_mat([[a] for a in v]) == fmpz_mat(90,1)

    binary_input = scratch/'generators.bin'
    with binary_input.open('wb') as f:
        f.write(struct.pack('<IIII',0x554e4954,28,43,90))
        for polynomial in polynomials:
            terms = polynomial.to_dict()
            f.write(struct.pack('<I',len(terms)))
            for (a,b), c in terms.items():
                text = str(c).encode()
                f.write(struct.pack('<III',a,b,len(text)))
                f.write(text)
    specification = scratch/'frames.txt'
    with specification.open('w') as f:
        for factor in certificate['row_primitive_factors']:
            f.write(str(len(factor))+' '+' '.join(map(str,factor))+'\n')
        f.write('2\n')
        for frame in certificate['frames']:
            columns = frame['columns']
            assert len(columns) == len(set(columns)) == 90 and all(0 <= c < 1232 for c in columns)
            f.write(' '.join(map(str,columns))+'\n')
    executable = scratch/'verify_unit_minors'
    subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'code/verify_first_I_unit_minors.cpp'),
                    *flint_flags(ROOT),'-o',str(executable)],check=True)
    output = scratch/'determinants.json'
    subprocess.run([str(executable),str(binary_input),str(specification),str(output)],
                   check=True,timeout=120)
    computed = json.loads(output.read_text())
    assert computed['prime'] == certificate['prime']
    assert len(computed['frames']) == 2
    for given, actual in zip(certificate['frames'],computed['frames']):
        assert actual['det_degree_mod'] == given['det_degree_mod']
        assert actual['cofactor_mod_p'] == given['cofactor_mod_p']
    p = certificate['prime']
    cofactors = [nmod_poly(frame['cofactor_mod_p'],p) for frame in certificate['frames']]
    assert cofactors[0].gcd(cofactors[1]).degree() == 0
    assert cofactors[0].degree() == degree['upper_bound']-199
    print('PASS exact boundary jets, degree bound, both fresh polynomial determinants and coprimality; S21 all-closed linear necessity')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_all_closed_linears')
    verify(parser.parse_args().scratch)
