#!/usr/bin/env python3
"""Eliminate p=-k-2 with two degree-33 determinants in the actual k field."""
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

CERT = 'certificates/first_I_diagonal_qplus_closed_H_quadbound_phase_unit.json.gz'


def compute():
    start = stage()
    a = working(('u', 'y', 'w', 'p', 'k'), [4, 3, 6, 5, 0])
    u, y, w, p, k = a.C.gens()
    old = archive(BASE)['fresh_genuine_w_two_way_original_graph_all_five_sources_and_units']
    phase = archive(GRAPH)
    previous = archive(QUADRATIC)
    polys = [fmpq_mpoly(previous['quadratic'], a.C)]
    polys += [primitive(a, fmpq_mpoly(v, a.C)) for v in old['actual_five_w_phase_polynomials'][:2]]
    a.units = [fmpq_mpoly(v, a.C) for v in old['actual_known_w_AS_unit_numerators']]
    assert all(a.unit(z) for z in [u, y-1, y+1, w])
    initial = sum(map(len, polys + a.units))
    counts = [initial]
    bound = a.bound

    def counted(G):
        counts[-1] += len(G)
        assert counts[-1] <= 100000
        return bound(G)

    a.bound = counted
    red = lambda G: reduce_k(a, G)[0]
    mul = a.pmul
    D = a.bound((11*k-5)*y+3-5*k)
    N = mul(2*k-2, y*y-1)
    p0 = -k-2
    assert str(D) == phase['closed_phase_gate_coefficient']
    assert a.bound(mul(D, u)-N) == fmpq_mpoly(phase['phase_gate_constant_term'], a.C)
    assert red(mul(2*k-2, -6-2*k)) == 8
    gate = a.bound(y-(4*k+13)/7)
    assert red(mul(11*k-5, gate)) == D
    assert red(mul(11*k-5, -27-11*k)) == 14

    def coeff(G, j, d):
        return coefficient(a, G, j, d)

    def sub(G):
        # Homogenized evaluation D^d G(N/D,y,w,-k-2,k), checked on full
        # monomials before any reduction; D is a unit on this closed part.
        d = int(G.degrees()[0])
        out = a.z
        powers = {}
        for exps, c in G.to_dict().items():
            i, j, h, t, l = map(int, exps)
            term = a.C.constant(c)
            for base, exp in ((D,d-i),(N,i),(y,j),(w,h),(p0,t),(k,l)):
                key = str(base), exp
                if key not in powers:
                    powers[key] = a.bound(base**exp)
                term = mul(term, powers[key])
            out = a.bound(out + term)
        return primitive(a, red(out))

    closed = []
    for i, G in enumerate(polys):
        counts.append(initial)
        value = sub(G)
        if i == 1:
            q, rem = divmod(value, y+1)
            assert not rem and mul(y+1, q) == value
            value = primitive(a, q)
        closed.append(value)
    assert [len(g) for g in closed] == [42, 72, 72]

    # The highest weighted faces share the direction w/y^2=1. Translate
    # w by y^2 so every determinant product has physical degree <=99.
    translated = []
    counts.append(sum(map(len, closed)))
    for value in closed:
        form = a.z
        for d in range(int(value.degrees()[2]), -1, -1):
            form = a.bound(mul(form, w+y*y) + coeff(value, 2, d))
        back = a.z
        for d in range(int(form.degrees()[2]), -1, -1):
            back = a.bound(mul(back, w-y*y) + coeff(form, 2, d))
        assert back == value
        translated.append(form)

    def res(G, H):
        # Homogeneous row degrees (2,3); possible drops on specialization
        # preserve the implication from a common finite root to zero resultant.
        assert [int(T.degrees()[2]) for T in (G, H)] == [2, 3]
        rows = []
        for T, other_degree in [(G, 3), (H, 2)]:
            row = [coeff(T, 2, i) for i in range(int(T.degrees()[2]), -1, -1)]
            for j in range(other_degree):
                rows.append([a.z]*j + row + [a.z]*(other_degree-1-j))
        minors = {0: a.o}
        for row in rows:
            following = {}
            for mask, minor in minors.items():
                for j, entry in enumerate(row):
                    if not entry or mask & (1 << j):
                        continue
                    next_mask = mask | (1 << j)
                    sign = -1 if (mask >> j).bit_count() % 2 else 1
                    following[next_mask] = a.bound(following.get(next_mask, a.z)
                                                   + sign * red(mul(entry, minor)))
            minors = following
        return primitive(a, minors[31])

    resultants = []
    for G in translated[1:]:
        counts.append(sum(map(len, translated)))
        resultants.append(res(translated[0], G))
    assert all(g.degrees()[1] == 33 for g in resultants)

    def monic(poly):
        lc = coeff(poly, 1, int(poly.degrees()[1]))
        assert all(m[:4] == (0, 0, 0, 0) for m in lc.to_dict())
        bar = a.bound(coeff(lc, 4, 0) + mul(coeff(lc, 4, 1), -2-k))
        norm = red(mul(lc, bar))
        assert norm.is_constant() and norm
        out = red(mul(poly, bar)/norm.leading_coefficient())
        assert coeff(out, 1, int(out.degrees()[1])) == a.o
        return out

    def divrem(G, T):
        degree = int(T.degrees()[1])
        assert coeff(T, 1, degree) == a.o
        q, rem = a.z, G
        while rem and int(rem.degrees()[1]) >= degree:
            d = int(rem.degrees()[1])
            term = mul(coeff(rem, 1, d), y**(d-degree))
            rem = red(a.bound(rem-mul(term, T)))
            assert not rem or int(rem.degrees()[1]) < d
            q = a.bound(q+term)
        assert red(a.bound(mul(q, T)+rem)) == G
        return q, rem

    counts.append(sum(map(len, resultants)))
    product = red(mul(gate**5, (y*y-1)**6))
    reduced = []
    for g in resultants:
        q, rem = divrem(g, product)
        assert not rem and q.degrees()[1] == 16
        reduced.append(monic(q))
    A, B = reduced
    sequence = []
    while B:
        _, rem = divrem(A, B)
        sequence.append(int(rem.degrees()[1]))
        A, B = B, monic(rem) if rem else a.z
    assert A == a.o
    assert time.monotonic()-start < 120
    signal.alarm(0)
    pins = [BASE, QUADRATIC, GRAPH, 'code/verify_first_I_diagonal_qplus_closed_H_quadbound_phase_unit.py']
    return {
        'pinned_sha256': {s: hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in pins},
        'closed_p': str(p0), 'closed_theta_numerator': str(N), 'closed_theta_denominator': str(D),
        'closed_sources': list(map(str, closed)), 'two_degree33_resultants': list(map(str, resultants)),
        'gcd': str(product), 'quotient_remainder_degrees': sequence,
        'global_p_plus_k_plus_two_unit': True,
        'all_fixed_parent_necessary_w_n_fibre_empty_or_one_reduced_point': True,
        'phase_terms': counts, 'max_bits': a.maxbits, 'native_products': a.products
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
    print('PASS p+k+2 unit and all fixed-parent fibres reduced of length at most one', result['phase_terms'])
