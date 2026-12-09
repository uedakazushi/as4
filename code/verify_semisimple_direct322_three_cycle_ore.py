"""Exact character blocks, 512 top supports and Ore compatibility in the 7-14-28 sector."""

import json
from itertools import combinations, product

import sympy as sp
from flint import fmpz_mat

from verify_semisimple_direct321_bounded_spectra import CERTIFICATE, galois_rep, quadratic_characters, koszul_positive, supported_orbits


def allowed_supports(order):
    weights = tuple(a % order for a in (1, 9, -7, -3))
    multiplicities = (1, 1, 1, 1)
    admissible = [relations for relations in quadratic_characters(multiplicities, order, weights)
                  if koszul_positive(multiplicities, order, weights, relations)]
    assert len(admissible) == 1
    relations = admissible[0]
    assert len(relations) == 6 and all(n == 1 for c, n in relations)
    orbits = supported_orbits(multiplicities, order, weights, relations)
    expected = ['aaad', 'abbb', 'abcd', 'abdc', 'acbd', 'acdb', 'adbc', 'adcb', 'bddd']
    assert [''.join('abcd'[i] for i in orbit[2][0][0]) for orbit in orbits] == expected
    accepted = []
    for mask in range(1 << len(orbits)):
        blocks = {c: set() for c, n in relations}
        for i, orbit in enumerate(orbits):
            if mask & (1 << i):
                for word, phase in orbit[2]:
                    character = (weights[word[0]] + weights[word[1]]) % order
                    blocks[character].add((word[:2], word[2:]))
        if any(not edges or len(edges) != len({i for i, j in edges}) * len({j for i, j in edges}) for edges in blocks.values()):
            continue
        forbidden = {i for edges in blocks.values() for i, j in edges}
        allowed = set(product(range(4), repeat=2)) - forbidden
        reachable = allowed | {(i, i) for i in range(4)}
        for k in range(4):
            reachable |= {(i, j) for i, j in product(range(4), repeat=2) if (i, k) in reachable and (k, j) in reachable}
        if any(sum((a, b) in allowed and (b, a) in reachable for b in range(4)) >= 2 for a in range(4)):
            continue
        accepted.append(mask)
    assert accepted == [252, 253, 254, 255, 508, 509, 510, 511]
    # The six rank-one relations from these blocks always have two cross terms.
    words_for_full = {w for o in orbits for w, phase in o[2]}
    pairs = [{''.join('abcd'[i] for i in w[:2]) for w in words_for_full if (weights[w[0]] + weights[w[1]]) % order == c} for c, n in relations]
    blocks_expected = [{'ab','ba'}, {'bd','db'}, {'ad','da'}, {'ac','ca','dd'}, {'bc','cb','aa'}, {'cd','dc','bb'}]
    assert {frozenset(b) for b in pairs} == {frozenset(b) for b in blocks_expected}


def check_ore():
    p, q, r, t = sp.symbols('p q r t', nonzero=True)
    u, v, w = t*p*q, t**9*r/p, t**(-3)/(q*r)
    # Diagonal Nakayama of the associated graded quantum algebra, via column products.
    assert [sp.cancel(x) for x in (u/(p*q), p*v/r, 1/(u*v*w), q*r*w)] == [t, t**9, t**(-7), t**(-3)]
    # Each active skew derivation coefficient gives a pair of Ore ambiguities.
    pairs = [(r, t**(-3), (r**(-2)-p*v, 1-q*w)),
             (q, t**(-1), (u-p, 1-r*w*q**(-2))),
             (p, t**9, (u-q*p**(-2), v-r))]
    for variable, chosen, conditions in pairs:
        remainders = [sp.fraction(sp.cancel(condition.subs(variable, chosen)))[0] for condition in conditions]
        assert all(sp.rem(value, t**28-1, t) == 0 for value in remainders)
        # One of the two factors is the defining linear gate times a Laurent monomial.
        quotients = [sp.factor(condition / (variable-chosen)) for condition in conditions]
        is_unit = []
        for quotient in quotients:
            numerator, denominator = sp.fraction(sp.cancel(quotient))
            is_unit.append(all(len(sp.Poly(factor, p, q, r, t).terms()) == 1 for factor in (numerator, denominator)))
        assert any(is_unit)
    scalings = [(1, 0, 1, -2), (-2, 1, 1, 0), (0, -2, 1, 1)]
    for n in range(1, 4):
        for sub in combinations(scalings, n):
            smith = fmpz_mat(sub).snf()
            assert [int(smith[i, i]) for i in range(n)] == ([1]*n if n < 3 else [1, 1, 7])


if __name__ == '__main__':
    for order in (7, 14, 28):
        allowed_supports(order)
    catalogue = json.loads(CERTIFICATE.read_text())
    for order, count in ((7, 2), (14, 2), (28, 4)):
        reference = [(name, tuple(v), n) for name, row in catalogue.items()
                     for q, v, n in row['galois_representatives'] if q == order]
        representative = galois_rep((1,)*4, order, (1, 9, -7, -3))
        assert reference == [('1,1,1,1', representative, count)]
    check_ore()
    print('PASS three-cycle spectra at orders 7, 14, 28, eight supports at each, Ore gates and all stabilizers')
