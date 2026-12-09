#!/usr/bin/env python3
"""Recompute the small exact phase equation in the genuine closed-H coordinates."""
import argparse
import hashlib
import signal
import time

from flint import fmpq_mpoly
from first_I_reflected_regular_points import ROOT, archive
from fixed_certificate_archive import write_new_archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import primitive
from first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import working, stage, reduce_k
from verify_first_I_diagonal_qplus_closed_H_quadbound import CERT as QUADRATIC, BASE

CERT = 'certificates/first_I_diagonal_qplus_closed_H_quadbound_phase_graph.json.gz'


def compute():
    started = stage()
    a = working(('u', 'y', 'w', 'p', 'k'), [4, 3, 6, 5, 0])
    u, y, w, p, k = a.C.gens()
    previous = archive(BASE)
    chart = previous['fresh_genuine_w_two_way_original_graph_all_five_sources_and_units']
    S = [primitive(a, fmpq_mpoly(g, a.C)) for g in chart['actual_five_w_phase_polynomials']]
    a.units = [fmpq_mpoly(g, a.C) for g in chart['actual_known_w_AS_unit_numerators']]
    prior = archive(QUADRATIC)
    assert prior['pinned_sha256'][BASE] == hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()
    q = a.bound(fmpq_mpoly(prior['quadratic'], a.C))
    terms = sum(map(len, S + a.units + [q]))
    original_bound = a.bound

    def count(G):
        nonlocal terms
        terms += len(G)
        assert terms <= 100000
        return original_bound(G)

    a.bound = count
    b = a.bound(w-y*y+1)
    first_divisor = a.pmul(b, y+1)
    second_divisor = a.pmul(a.pmul(4*(1-u), y*p), b)
    assert a.unit(first_divisor) and a.unit(second_divisor) and a.unit(w)
    numerator = a.bound(a.pmul(2*y, S[0]) - a.pmul(2*y*(y+1), S[1]) - S[2])
    T, rem = divmod(numerator, first_divisor)
    assert not rem and a.pmul(T, first_divisor) == numerator
    raw = a.bound(a.pmul(-u+y*y+1, q) - T)
    linear, rem = divmod(raw, second_divisor)
    assert not rem and a.pmul(linear, second_divisor) == raw and len(linear) == 12
    D = a.bound((11*k-5)*y+3-5*k)
    C = a.bound(a.pmul(D, u) + a.pmul(2-2*k, y*y-1))
    phase_scale = 8-20*k
    expected, _ = reduce_k(a, a.bound(a.pmul(a.pmul(phase_scale, p+k+2), w) + C))
    assert expected == linear
    norm, _ = reduce_k(a, a.pmul(phase_scale, 48+20*k))
    assert norm == -16
    den = a.pmul(phase_scale, w)
    num, _ = reduce_k(a, a.bound(-a.pmul(den, k+2) - C))
    assert a.bound(a.pmul(den, p) - num) == linear
    assert time.monotonic() - started < 120
    signal.alarm(0)
    pins = [BASE, QUADRATIC, 'code/verify_first_I_diagonal_qplus_closed_H_quadbound_phase_graph.py']
    return {
        'pinned_sha256': {path: hashlib.sha256((ROOT/path).read_bytes()).hexdigest()
                          for path in pins},
        'genuine_w_gate': str(b), 'first_divisor': str(first_divisor),
        'second_divisor': str(second_divisor), 'second_quadratic': str(T),
        'global_phase_linear': str(linear), 'phase_numerator': str(num),
        'phase_denominator': str(den), 'closed_phase_gate_coefficient': str(D),
        'phase_gate_constant_term': str(C), 'phase_terms': terms,
        'native_products': a.products, 'max_bits': a.maxbits,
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
    print('PASS genuine global phase graph:', result['global_phase_linear'])
