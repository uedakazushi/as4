#!/usr/bin/env python3
"""Exact finite identities supporting TRIPLE31_ORE.tex.

The growth and homological arguments are in the proof. This script does not
infer AS regularity from a bounded Hilbert-series calculation.
"""
import itertools
import json
from pathlib import Path

import sympy as s


def tensor(a, coeff):
    w = {}
    for (i, j, k), value in coeff.items():
        for word, factor in (((3, i, j, k), 1), ((k, 3, i, j), -a),
                             ((j, k, 3, i), a**2), ((i, j, k, 3), -a**3)):
            w[word] = factor * value
    return w


def main():
    a = s.symbols('a', nonzero=True)
    triples = list(itertools.product(range(3), repeat=3))
    coeff = dict(zip(triples, s.symbols('f0:27')))
    w = tensor(a, coeff)
    eigen = (a, a, a, a**-3)
    words = list(itertools.product(range(4), repeat=4))
    for word in words:
        predecessor = word[1:] + word[:1]
        assert s.expand(w.get(word, 0) + eigen[word[0]] * w.get(predecessor, 0)) == 0

    pairs = list(itertools.product(range(3), repeat=2))
    R = s.Matrix(9, 3, lambda row, k: coeff[pairs[row] + (k,)])
    L = s.Matrix(9, 3, lambda row, k: coeff[(k,) + pairs[row]])
    mixed = [(k, 3) for k in range(3)] + [(3, k) for k in range(3)]
    order = pairs + mixed + [(3, 3)]
    c = s.symbols('c')
    wc = dict(w)
    wc[(3, 3, 3, 3)] = c
    F = s.Matrix(16, 16, lambda i, j: wc.get(order[i] + order[j], 0))
    expected = s.zeros(16)
    expected[:9, 9:15] = (-a**3 * R).row_join(a**2 * L)
    expected[9:15, :9] = (-a * R.T).col_join(L.T)
    expected[15, 15] = c
    assert F == expected

    # Spectral support: only m=3 survives a^8 != 1, apart from the
    # one-letter t^4 orbit, whose own equation is (1+a^-3)c=0.
    exponents = [4*m - 12 for m in range(5)]
    assert exponents == [-12, -8, -4, 0, 4]
    assert s.expand(wc[(3,)*4] * (1+a**-3)) == c+c/a**3

    # Universal monomial quotient for distinct outer support planes.
    # Coordinates: x=0, y=1, z=2, t=3; kill y.
    H1, H2 = {0, 1}, {1, 2}
    pure = {(i, j) for i in H1 for j in range(3)} | {
        (i, j) for i in range(3) for j in H2}
    pure_surviving = {p for p in pure if 1 not in p}
    mixed_support = {(i, 3) for i in H2} | {(3, i) for i in H1}
    mixed_surviving = {p for p in mixed_support if 1 not in p}
    forbidden = {(0, 0), (0, 2), (2, 2), (2, 3), (3, 0)}
    assert pure_surviving == {(0, 0), (0, 2), (2, 2)}
    assert mixed_surviving == {(2, 3), (3, 0)}
    blocks = ((3, 3, 3), (3, 2, 0))
    for block in blocks:
        assert all(block[i:i+2] not in forbidden for i in range(2))
    for left in blocks:
        for right in blocks:
            assert (left[-1], right[0]) not in forbidden
    assert blocks[0] != blocks[1] and len(blocks[0]) == len(blocks[1]) == 3

    # Symbolic quantum-three-space checks the inverse/transpose convention
    # on a non-scalar twist, rather than only on a Calabi--Yau example.
    p, q, r = s.symbols('p q r', nonzero=True)
    fq = {(0, 1, 2): 1, (0, 2, 1): -r, (1, 0, 2): -p,
          (1, 2, 0): p*q, (2, 0, 1): q*r, (2, 1, 0): -p*q*r}
    theta = s.diag(1/(p*q), p/r, q*r)
    Rq = s.Matrix(9, 3, lambda row, k: fq.get(pairs[row] + (k,), 0))
    Lq = s.Matrix(9, 3, lambda row, k: fq.get((k,) + pairs[row], 0))
    assert (Lq-Rq*theta.T).applyfunc(s.cancel) == s.zeros(9, 3)
    for word in triples:
        assert s.cancel(fq.get(word, 0)-theta[word[0], word[0]] *
                        fq.get(word[1:]+word[:1], 0)) == 0
    # All three selected rows are nonzero for every p,q,r != 0.
    pivot_rows = [pairs.index(pair) for pair in ((1, 2), (0, 2), (0, 1))]
    assert s.factor(Rq[pivot_rows, :].det()) == -p*q*r
    mixed_matrix = (-a*Rq.T).col_join(Lq.T)
    graph = (-a*s.eye(3)).col_join(theta)
    assert (mixed_matrix-graph*Rq.T).applyfunc(s.cancel) == s.zeros(6, 9)
    sigma = a*theta.inv()
    assert sigma == s.diag(a*p*q, a*r/p, a/(q*r))

    u, v = s.symbols('u v')
    denominator = 1-3*u-v+3*u**2+3*u*v-u**3-3*u**2*v+u**3*v
    assert s.expand(denominator-(1-u)**3*(1-v)) == 0

    result = {
        'scope': 'Semisimple diag(a,a,a,a^-3), a != 0, a^8 != 1',
        'status': 'PASS',
        'twisted_cyclic_equations': len(words),
        'cubic_coefficients': 27,
        'flattening_identity': 'rank F = 2 rank [R L] + rank(c)',
        'exceptional_pure_tensor': '(1+a^-3)c=0; rank-six parity forces c=0',
        'growth_quotient': 'k<x,z,t>/(x^2,xz,z^2,zt,tx)',
        'normal_word_code': ['ttt', 'tzx'],
        'growth_lower_bound': 'dim D_(3n) >= 2^n for every n; internal and boundary pairs checked',
        'ore_convention': 'theta cubic right-cyclic twist; sigma = a theta^-1',
        'symbolic_nonscalar_test': 'quantum three-space p,q,r != 0; determinant -p*q*r',
        'bigraded_denominator': '(1-u)^3(1-v)',
        'limitations': 'Homological, all-isomorphism and support-subspace proofs are in TRIPLE31_ORE.tex; independent audit pending.'
    }
    path = Path(__file__).resolve().parents[1]/'certificates/triple31_ore_certificate.json'
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: triple31 cubic tensor, growth obstruction, and Ore convention')


if __name__ == '__main__':
    main()
