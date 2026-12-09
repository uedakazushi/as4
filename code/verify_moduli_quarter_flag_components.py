"""Both primitive fourth-root planes: all finite markers and the one-pure limit."""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from semisimple_fourth_root_two_planes import H0, H1, K, MIXED, PURE, X, both_pure
from verify_semisimple_fourth_root_two_planes_single_pure import source
from verify_moduli_nil22_retwists import theta_ranks


def blocks(template, entries):
    even, mixed, _ = template
    values = {atom: entries.get(int(str(atom)[1:]), 0) for atom in K.free_symbols}
    return even, mixed.subs(values)


def diagonal(t):
    return {11: -t/4-sp.I/t, 14: sp.I*t/2, 17: 1,
            18: -sp.I*t/2, 26: sp.I-t**2/4, 28: t}


def limit():
    s = sp.Symbol('s', nonzero=True)
    data = blocks(both_pure(H0), diagonal(-sp.I*s**4))
    end = blocks(source([0,1,-sp.I,0]), {11:1,17:1,26:sp.I,28:-sp.I})
    weights = dict(zip('abcd', (0,-2,1,-1)))
    for words, start, target in zip((PURE,MIXED), data, end):
        for r, c in product(range(8), repeat=2):
            weight = 2 + sum(weights[j] for j in words[r]+words[c])
            entry = sp.cancel(start[r,c]*s**weight)
            assert sp.cancel(entry.subs(s,0)-target[r,c]) == 0


def rank_test(template, entries, iota):
    prime = 97
    matrix = sp.zeros(16)
    for words, block in zip((PURE,MIXED), blocks(template, entries)):
        coords = [4*'abcd'.index(w[0])+'abcd'.index(w[1]) for w in words]
        for r, c in product(range(8), repeat=2):
            n, d = block[r,c].subs(sp.I,iota).as_numer_denom()
            matrix[coords[r],coords[c]] = int(n)*pow(int(d),-1,prime) % prime
    gram = DomainMatrix.from_Matrix(matrix).convert_to(sp.GF(prime))
    pivots = gram.rref()[1]
    assert len(pivots) == 6
    return theta_ranks(gram.extract(range(16), pivots))


def check(iota):
    def root(n):
        return next(x for x in range(97) if (x*x-n) % 97 == 0)
    flag = both_pure(H0)
    samples = [(flag, diagonal(sp.Integer(1)), 44),
               (both_pure(H1), {12:2*sp.I,13:2,19:sp.I,27:1}, 44)]
    for h in (root(-iota), -root(-iota)):
        for coordinate in (17,26):
            samples.append((flag,{11:-sp.I*h,14:-h,18:h,coordinate:1},45))
    symmetric = source([0,1,1,0])
    alternating = source([0,1,-1,0])
    for h in (root(iota), -root(iota)):
        samples.append((symmetric,{11:1,26:1,14:sp.I*h,18:h},45))
        samples.append((alternating,{11:1,26:1,14:-sp.I*h,18:h},45))
    h = root(49)
    t = sp.Rational(iota,h)
    samples.append((symmetric,{18:h,14:-h,19:1,27:1,28:t,11:1/(2*t),
                               17:1/t,26:-1/t,12:-sp.Rational(1,2),13:-sp.Rational(1,2)},45))
    samples.append((source([0,1,-sp.I,0]),{11:1,17:1,26:sp.I,28:-sp.I},44))
    for template, entries, expected in samples:
        assert rank_test(template, entries, iota) == (44, expected)


if __name__ == '__main__':
    limit()
    for iota in (22,75):
        check(iota)
    print("PASS all cyclic limit coefficients, two fourth-root residues and all finite flag rows")
