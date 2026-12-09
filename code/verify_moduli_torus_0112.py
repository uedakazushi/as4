"""Exact support-lattice, spectrum and four-simple chart checks for weights 0112."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import lcm

POINTS = tuple((j, k) for j in range(3) for k in range(5 - 2*j))
WEIGHTS = set(permutations((0, 1, 1, 2)))
PROFILES = {
    "sign": {(0, 0, 0), (8, 8, 0), (0, 8, 8)},
    "quarter": {(4, 4, 8), (12, 12, 8), (4, 12, 0)},
    "simple4": {(0, 8, 0), (4, 12, 8)},
    "simple8": {(2, 10, 4), (6, 14, 12)},
    "double8": {(2, 10, 12), (6, 14, 4)},
    "binary4": {(0, 4, 12), (0, 12, 4), (4, 8, 4), (8, 12, 12)},
}
SPECTRA = {
    "sign": [(0, 0, 8, 8)],
    "quarter": [(4, 4, 12, 12)],
    "simple4": [(0, 4, 8, 12)],
    "simple8": [(2, 6, 10, 14)],
    "double8": [(2, 2, 10, 10), (6, 6, 14, 14)],
    "binary4": [(4, 4, 0, 8), (12, 12, 0, 8)],
}


def profiles():
    answer = set()
    for p, q, r in combinations(POINTS, 3):
        det = abs((q[0]-p[0])*(r[1]-p[1])-(r[0]-p[0])*(q[1]-p[1]))
        if det == 0:
            continue
        for m, n in product(range(det), repeat=2):
            s, t = Fraction(m, det), Fraction(n, det)
            def value(pair):
                return (pair[0]*s + pair[1]*t) % 1
            w = value(p)
            if value(q) != w or value(r) != w:
                continue
            mixed = [k for j, k in POINTS if j == 1 and value((j,k)) == w]
            if not mixed or max(mixed) == 0 or min(mixed) == 2:
                continue
            for h in range(4):
                gamma = (h-w)/4
                answer.add(((gamma+t) % 1, gamma % 1, (s+2*gamma) % 1))
    return answer


def check_spectra():
    initial = profiles()
    assert len(initial) == 44
    assert {lcm(*(x.denominator for x in p)) for p in initial} == {1,2,3,4,6,8,12}
    final = {((9*b) % 1, (9*c) % 1, (9*p) % 1) for b,c,p in initial}
    assert len(final) == 28
    scaled = {(min(b,c)*16, max(b,c)*16, p*16) for b,c,p in final}
    assert scaled == set.union(*PROFILES.values())
    for name, wanted in PROFILES.items():
        options = {(min(b,c), max(b,c), (a+d) % 16)
                   for spectrum in SPECTRA[name] for a,b,c,d in permutations(spectrum)}
        assert wanted <= options


def check_rank_one():
    directions = {(1-j, 1-k) if j == 0 else (j-1,k-1) for j,k in POINTS}
    directions.discard((0,0))
    directions.discard((0,-1))
    for x,y in directions:
        character = (x, y, -2*x-y, x)
        allowed = [(0,0,0,1), (0,1,2,3), (0,1,2,4), (0,1,2,5)]
        assert any(sum(c*w for c,w in zip(character,perm)) == 0
                   for u in allowed for perm in permutations(u))
    assert sorted(directions) == [(0,1),(1,-3),(1,-2),(1,-1),(1,0),(1,1)]


def check_simple_supports():
    from verify_semisimple_fourth_root_simple import MASKS, orbits
    from verify_semisimple_eighth_root_odd import WORDS
    charts = [(tuple(''.join('abcd'[i] for i in orbit[2][0][0])
                     for orbit in orbits(j)), masks)
              for j,masks in enumerate(MASKS)]
    charts += [(line.split(), masks) for line,masks in zip(WORDS, [
        (255,), (1720,1721,1976,1977,2040,3771,4027,16120,16376,46350), (751,)])]
    counts = {}
    for words,masks in charts:
        for mask in masks:
            active = [w for j,w in enumerate(words) if mask >> j & 1]
            compatible = [p for p in WEIGHTS if all(sum(p[ord(x)-97] for x in w) == 4
                                                    for w in active)]
            if compatible:
                counts[mask] = len(compatible)
            if mask == 487:
                assert all(p[0] == p[2] == 1 for p in compatible)
    assert counts == {126:2, 359:2, 487:2, 1720:12, 1721:2, 1976:4}


def check_component():
    import sympy as sp
    from sympy.polys.matrices import DomainMatrix
    from verify_moduli_nil22_retwists import theta_ranks
    from verify_semisimple_fourth_root_simple import normalized, orbits

    table = orbits(2)
    active, basis = normalized(table, 487)
    assert basis == [0,5,7]
    indices = {j:next(q for q in basis if table[q][0] == table[j][0]) for j in active}
    words = [row[2][0][0] for row in table]
    # Starting exponents in a primitive sixteenth root: t = xi^3, e = 1.
    initial = {0:0, 1:14, 2:13, 5:0, 6:3, 7:0, 8:6}
    result = []
    for j in range(8):
        weights = (0,2*j,0,-2*j)
        permutation = (0,3,2,1) if j % 2 else (0,1,2,3)
        entries = {}
        for index in active:
            for word,phase in table[index][2]:
                image = tuple(permutation[x] for x in word)
                entries[image] = (initial[index] + 2*phase
                                  - sum(k*weights[x] for k,x in enumerate(word))) % 16
        normalized_entry = {k:(entries[words[k]]-entries[words[indices[k]]]) % 16 for k in active}
        t = normalized_entry[6]
        e = (t+normalized_entry[2]) % 16
        assert normalized_entry[1] == (8+2*t) % 16 and normalized_entry[8] == 2*t % 16
        result.append((t,e))
    assert result == [(3,0),(15,8),(15,0),(3,8),(11,0),(7,8),(7,0),(11,8)]

    x = sp.Symbol('x')
    field = sp.QQ.alg_field_from_poly(sp.Poly(x**8+1,x), "xi")
    scale = [field.one,field.convert(2),field.one,field.convert(sp.Rational(1,2))]
    entries = {}
    for j in active:
        for (a,b,c,d), phase in table[j][2]:
            entries[4*c+d,4*a+b] = field.unit**((initial[j]+2*phase) % 16)/scale[d]
    top = DomainMatrix.from_dok(entries,(16,16),field)
    pivots = top.rref()[1]
    assert len(pivots) == 6 and theta_ranks(top.extract(range(16),pivots)) == (44,45)


if __name__ == "__main__":
    check_rank_one()
    check_spectra()
    check_simple_supports()
    check_component()
    print("PASS: 0112 support directions, 44 finite profiles, 16 reduced profiles and marked charts; 487 orbit and exact ranks (44,45).")
