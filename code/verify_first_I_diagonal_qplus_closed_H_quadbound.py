#!/usr/bin/env python3
"""Fixed exact degree-two bound for every admissible closed parent fibre."""
import argparse
import hashlib
import signal
import time

from flint import fmpq_mpoly

from first_I_reflected_regular_points import ROOT, archive
from fixed_certificate_archive import write_new_archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient, primitive
from first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import (
    working, stage, reduce_k,
)
from verify_first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import CERT as BASE

CERT = 'certificates/first_I_diagonal_qplus_closed_H_quadbound.json.gz'


def compute():
    started = stage()
    a = working(('u', 'y', 'w', 'p', 'k'), [4, 3, 6, 5, 0])
    u, y, w, p, k = a.C.gens()
    previous = archive(BASE)
    chart = previous['fresh_genuine_w_two_way_original_graph_all_five_sources_and_units']
    assert previous['actual_7u_plus_k_minus_3_unit_on_entire_current_H0_AS_domain']
    F = [a.bound(fmpq_mpoly(v, a.C)) for v in chart['actual_five_w_phase_polynomials']]
    a.units = [a.bound(fmpq_mpoly(v, a.C)) for v in chart['actual_known_w_AS_unit_numerators']]
    red = lambda G: reduce_k(a, G)[0]
    mul = a.pmul

    def coeff(G, var, degree):
        return coefficient(a, G, var, degree)

    def at(G, var, value):
        out = a.z
        for i in range(int(G.degrees()[var]), -1, -1):
            out = red(a.bound(mul(out, value) + coeff(G, var, i)))
        return out

    def scale(G):
        result = primitive(a, G)
        ratio = G.leading_coefficient() / result.leading_coefficient()
        assert mul(result, a.C.constant(ratio)) == G
        return result

    # All retained values and all subsequent intermediate checked polynomials
    # are counted, including repeated checks and the explicit f corrections.
    initial = sum(map(len, F + a.units))
    phase_terms = [initial]
    basebound = a.bound

    def counted(G):
        phase_terms[-1] += len(G)
        assert phase_terms[-1] <= 100000
        return basebound(G)

    a.bound = counted
    known = [y + 1, u + y*y - 1, w - y*y + 1, y - 1, u, p]
    assert all(a.unit(t) for t in known)
    divisor = mul(mul(known[0], known[1]**2), known[2])
    raw = a.bound(mul(y, F[3]) + mul(2*(u-y*y-1), F[2]))
    unscaled, rem = divmod(raw, divisor)
    assert not rem and mul(divisor, unscaled) == raw
    quadratic = scale(unscaled)
    leading = a.bound((6*k-4)*u + (43*k-17)*p - 34*k + 14)
    assert coeff(quadratic, 2, 2) == mul(p, leading)
    # Only a nonzero number-field constant is inverted.
    slope = 43*k - 17
    conjugate = -43*k - 103
    assert red(mul(slope, conjugate)) == -98
    pi = red(mul(conjugate, -(6*k-4)*u + 34*k-14) / -98)
    assert not at(leading, 3, pi)
    assert red(mul(slope, p-pi)) == leading

    phase_terms.append(initial + sum(map(len, [quadratic, leading, pi])))
    linear = scale(at(quadratic, 3, pi))
    assert linear.degrees()[2] == 1
    constant = coeff(linear, 2, 0)
    quotient, rem = divmod(constant, y-1)
    assert not rem and mul(quotient, y-1) == constant
    g0, g1 = scale(quotient), scale(coeff(linear, 2, 1))
    B, C = [scale(at(F[i], 3, pi)) for i in (0, 1)]
    residual = scale(red(a.bound(mul(coeff(C, 2, 3), B) - mul(coeff(B, 2, 3), C))))
    assert residual.degrees()[2] == 2
    h = scale(coeff(residual, 2, 2))

    # Sylvester determinants in Q[k]/(f)[u], via signed minors of initial rows.
    def resultant(G, H):
        d, e = int(G.degrees()[1]), int(H.degrees()[1])
        coefficients = [[coeff(poly, 1, i) for i in range(deg, -1, -1)]
                        for poly, deg in [(G, d), (H, e)]]
        matrix = []
        for row, count in zip(coefficients, (e, d)):
            for j in range(count):
                matrix.append([a.z]*j + row + [a.z]*(count-1-j))
        assert len(matrix) == 5 and all(len(row) == 5 for row in matrix)
        minors = {0: a.o}
        for row in matrix:
            new = {}
            for mask, minor in minors.items():
                for col, entry in enumerate(row):
                    if not entry or mask & (1 << col):
                        continue
                    key = mask | (1 << col)
                    sign = -1 if (mask >> col).bit_count() % 2 else 1
                    value = red(mul(minor, entry))
                    new[key] = a.bound(new.get(key, a.z) + sign * value)
            minors = new
        return scale(minors[31])

    phase_terms.append(sum(map(len, [g0, g1, h])))
    r1, r2 = resultant(g1, g0), resultant(g1, h)
    assert r1.degrees()[0] == 14 and r2.degrees()[0] == 22

    # Monic Euclidean division with explicit re-multiplication. Every division
    # is by a numeric constant in K; no parent-dependent factor is inverted.
    phase_terms.append(len(r1) + len(r2))
    dividend, divisor_u = r2, r1
    divisions = []
    while divisor_u:
        deg = int(divisor_u.degrees()[0])
        lc = coeff(divisor_u, 0, deg)
        assert all(m[:4] == (0, 0, 0, 0) for m in lc.to_dict())
        bar = at(lc, 4, -k-2)
        norm = red(mul(lc, bar))
        assert norm.is_constant() and norm
        monic = red(mul(divisor_u, bar) / norm.leading_coefficient())
        assert coeff(monic, 0, deg) == a.o
        quotient, rem = a.z, dividend
        while rem and int(rem.degrees()[0]) >= deg:
            d = int(rem.degrees()[0])
            term = mul(coeff(rem, 0, d), u**(d-deg))
            rem = red(a.bound(rem - mul(term, monic)))
            assert not rem or int(rem.degrees()[0]) < d
            quotient = a.bound(quotient + term)
        assert red(a.bound(mul(quotient, monic) + rem)) == dividend
        divisions.append([int(dividend.degrees()[0]), deg, int(rem.degrees()[0])])
        dividend, divisor_u = monic, rem

    gate = a.bound(u + (13*k-5)/7)
    assert red(mul((5*k+11)/7, gate)) == pi
    assert red(mul((5*k+11)/7, (1-5*k)/7)) == a.C.constant(-2)/7
    expected = red(mul(u**3, mul(gate, gate)))
    assert dividend == expected
    assert time.monotonic() - started < 120
    signal.alarm(0)
    pins = [BASE, 'code/verify_first_I_diagonal_qplus_closed_H_quadbound.py',
            'code/first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three.py',
            'code/first_I_diagonal_A_zero_V_zero_global_two_annihilators.py',
            'code/first_I_diagonal_h_u_split_quadric_frame.py']
    return {
        'pinned_sha256': {path: hashlib.sha256((ROOT/path).read_bytes()).hexdigest()
                          for path in pins},
        'scope': 'Adopted263 closed H=0 actual general qplus parent theta,y,p,k fixed; all k conjugates.',
        'quadratic': str(quadratic), 'leading_gate': str(leading),
        'closed_p': str(pi), 'closed_linear': str(linear),
        'closed_normalized_coefficients': list(map(str, [g0, g1, h])),
        'closed_fallback_quadratic': str(residual),
        'resultants': list(map(str, [r1, r2])), 'euclidean_degree_triples': divisions,
        'resultant_monic_gcd': str(expected), 'full_phase_term_counts': phase_terms,
        'native_products': a.products, 'max_bits': a.maxbits,
        'necessary_w_n_fibre_length_at_most_two_for_each_fixed_parent': True,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.generate:
        write_new_archive(ROOT/CERT, result)
    else:
        assert result == archive(CERT)
    print('PASS closed H=0 all fixed-parent fibre lengths <=2', result['full_phase_term_counts'])
