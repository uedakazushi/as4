#!/usr/bin/env python3
"""Exclude the coefficient-zero slice of the global affine theta equation."""
import argparse
import hashlib
import signal
import time

from flint import fmpq_mpoly
from first_I_reflected_regular_points import ROOT, archive
from fixed_certificate_archive import write_new_archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient, primitive
from first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import working, stage, reduce_k
from verify_first_I_diagonal_qplus_closed_H_quadbound_phase_graph import CERT as GRAPH, QUADRATIC, BASE

CERT = 'certificates/first_I_diagonal_qplus_closed_H_quadbound_theta_graph.json.gz'


def compute():
    start = stage()
    a = working(('u', 'y', 'w', 'p', 'k'), [4, 3, 6, 5, 0])
    u, y, w, p, k = a.C.gens()
    chart = archive(BASE)['fresh_genuine_w_two_way_original_graph_all_five_sources_and_units']
    phase = archive(GRAPH)
    inputs = [a.bound(fmpq_mpoly(archive(QUADRATIC)['quadratic'], a.C))]
    inputs += [primitive(a, fmpq_mpoly(t, a.C)) for t in chart['actual_five_w_phase_polynomials'][:2]]
    a.units = [fmpq_mpoly(t, a.C) for t in chart['actual_known_w_AS_unit_numerators']]
    assert all(a.unit(t) for t in (w, p, u))
    initial = sum(map(len, inputs + a.units))
    counts = [initial]
    original_bound = a.bound

    def counted(G):
        counts[-1] += len(G)
        assert counts[-1] <= 100000
        return original_bound(G)

    a.bound = counted
    red = lambda G: reduce_k(a, G)[0]
    mul = a.pmul
    coeff = lambda G, i, d: coefficient(a, G, i, d)

    def sub(G, var, x):
        out = a.z
        for i in range(int(G.degrees()[var]), -1, -1):
            out = red(a.bound(mul(out, x) + coeff(G, var, i)))
        return out

    y0 = a.bound((4*k+13)/7)
    D = a.bound(fmpq_mpoly(phase['closed_phase_gate_coefficient'], a.C))
    assert red(mul(11*k-5, y-y0)) == D
    assert red(mul(11*k-5, -27-11*k)) == 14
    scale = 8-20*k
    inv_scale = -(48+20*k)/16
    assert red(mul(scale, inv_scale)) == a.o
    PN = sub(fmpq_mpoly(phase['phase_numerator'], a.C), 1, y0)
    PN = red(mul(PN, inv_scale))
    assert fmpq_mpoly(phase['phase_denominator'], a.C) == mul(scale, w)
    assert PN == a.bound((-k-2)*w+(240*k+584)/49)
    closed = []
    for G in inputs:
        counts.append(initial)
        T = sub(G, 1, y0)
        degree = int(T.degrees()[3])
        assert degree == 2
        out = a.z
        for i in range(degree+1):
            term = mul(mul(coeff(T, 3, i), PN**i), w**(degree-i))
            out = a.bound(out + term)
        raw = red(out)
        q, r = divmod(raw, w)
        assert not r and mul(q, w) == raw
        closed.append(primitive(a, q))
    assert [int(g.degrees()[2]) for g in closed] == [3,4,4]

    def res(G, H):
        rows = []
        for T, count in [(G,4),(H,3)]:
            row = [coeff(T, 2, i) for i in range(int(T.degrees()[2]), -1, -1)]
            rows += [[a.z]*j + row + [a.z]*(count-1-j) for j in range(count)]
        minors = {0: a.o}
        for row in rows:
            newer = {}
            for mask, minor in minors.items():
                for j, entry in enumerate(row):
                    if not entry or mask & (1 << j):
                        continue
                    m = mask | (1 << j)
                    sign = -1 if (mask >> j).bit_count() % 2 else 1
                    newer[m] = a.bound(newer.get(m, a.z) + sign*red(mul(minor, entry)))
            minors = newer
        return primitive(a, minors[127])

    res_pair = []
    for G in closed[1:]:
        counts.append(sum(map(len, closed)))
        res_pair.append(res(closed[0], G))
    assert [int(g.degrees()[0]) for g in res_pair] == [18,16]

    def gcd_pair(G, H, var):
        x = a.C.gens()[var]

        def monic(poly):
            lc = coeff(poly, var, int(poly.degrees()[var]))
            assert all(m[:4] == (0,0,0,0) for m in lc.to_dict())
            bar = sub(lc, 4, -k-2)
            norm = red(mul(lc, bar))
            assert norm.is_constant() and norm
            M = red(mul(poly, bar) / norm.leading_coefficient())
            assert coeff(M, var, int(M.degrees()[var])) == a.o
            return M

        first, second = monic(G), monic(H)
        while second:
            d = int(second.degrees()[var])
            rem, quotient = first, a.z
            while rem and int(rem.degrees()[var]) >= d:
                ell = int(rem.degrees()[var])
                t = mul(coeff(rem, var, ell), x**(ell-d))
                quotient = a.bound(quotient+t)
                rem = red(a.bound(rem-mul(second, t)))
                assert not rem or int(rem.degrees()[var]) < ell
            assert red(a.bound(mul(second, quotient)+rem)) == first
            first, second = second, monic(rem) if rem else a.z
        return first

    counts.append(sum(map(len, res_pair)))
    common = gcd_pair(*res_pair, 0)
    u0 = a.bound(-(88*k+188)/49)
    assert common == mul(u**2, u-u0)
    counts.append(sum(map(len, closed)))
    fibre = [sub(g, 0, u0) for g in closed[:2]]
    w0 = a.bound((104*k+240)/49)
    fixed = gcd_pair(*fibre, 2)
    assert fixed == w-w0 and not sub(PN, 2, w0)
    signal.alarm(0)
    assert time.monotonic()-start < 120
    pins = [BASE, QUADRATIC, GRAPH, 'code/verify_first_I_diagonal_qplus_closed_H_quadbound_theta_graph.py']
    return {'pinned_sha256': {s: hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in pins},
            'excluded_y': str(y0), 'closed_pw': str(PN), 'closed_sources': list(map(str, closed)),
            'resultants': list(map(str, res_pair)), 'theta_gcd': str(common),
            'w_gcd_at_only_admissible_theta': str(fixed), 'p_zero_contradiction': True,
            'D_global_unit': True, 'phase_terms': counts, 'native_products': a.products,
            'max_bits': a.maxbits}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.generate:
        write_new_archive(ROOT/CERT, result)
    else:
        assert result == archive(CERT)
    print('PASS global theta graph and excluded closed y value', result['phase_terms'])
