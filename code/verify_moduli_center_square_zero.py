#!/usr/bin/env python3
"""Exact checks for the semisimple central-square-zero boundary.

SymPy only.  The vector bundle and irreducibility arguments are in
papers/as4-moduli.tex (central-square-zero subsection); no finite sample substitutes for them.
"""
from itertools import combinations_with_replacement, permutations, product
import sympy as s


TRIPLES = list(combinations_with_replacement(range(3), 3))
PAIRS = [(1, 2), (2, 0), (0, 1)]
SYMMETRIC = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]


def tensor(coefficients):
    return {ijk: coefficients[tuple(sorted(ijk))] for ijk in product(range(3), repeat=3)}


def fcol(F, i, j):
    return s.Matrix([F[a, i, j] for a in range(3)])


def curvature(F, H):
    return s.Matrix(3, 3, lambda a, b:
        (fcol(F, PAIRS[a][0], PAIRS[b][1]).T * H *
         fcol(F, PAIRS[a][1], PAIRS[b][0]))[0]
        - (fcol(F, PAIRS[a][0], PAIRS[b][0]).T * H *
           fcol(F, PAIRS[a][1], PAIRS[b][1]))[0])


def symmetric_vector(M):
    return s.Matrix([M[i, j] for i, j in SYMMETRIC])


def curvature_operator(F):
    cols = []
    for i, j in SYMMETRIC:
        H = s.zeros(3)
        H[i, j] = H[j, i] = 1
        cols.append(symmetric_vector(curvature(F, H)))
    return s.Matrix.hstack(*cols)


def zero(expr):
    return s.expand(expr) == 0


def universal_identity():
    coeffs = dict(zip(TRIPLES, s.symbols('f0:10')))
    F = tensor(coeffs)
    C = curvature_operator(F)
    C2 = (C*C).applyfunc(s.expand)
    gamma = s.expand(s.trace(C2)/6)
    assert zero(s.trace(C))
    assert all(zero(x) for x in C2-gamma*s.eye(6))
    c, d = s.symbols('c d')
    special = {coeffs[t]: (c if t[0] == t[-1] else d if t == (0, 1, 2) else 0)
               for t in TRIPLES}
    assert zero(gamma.subs(special)-(d**4-c**3*d))
    Cs = C.subs(special)
    for j in range(3):
        assert Cs[j, j] == d**2
        assert Cs[j, j+3] == -c**2
        assert Cs[j+3, j] == c*d
        assert Cs[j+3, j+3] == -d**2
    off = Cs.copy()
    for j in range(3):
        off[j, j] = off[j, j+3] = off[j+3, j] = off[j+3, j+3] = 0
    assert off == s.zeros(6)
    print('PASS: tr(C_F)=0 and C_F^2=gamma(F) I, all ten cubic coefficients')
    print('gamma monomials:', len(s.Poly(gamma, *coeffs.values()).terms()))
    print('PASS: Hesse gamma=d^4-c^3 d and three identical 2x2 blocks')


def epsilon(t):
    if len(set(t)) < 3:
        return 0
    return (-1)**sum(int(bool(t[i] > t[j])) for i in range(3) for j in range(i+1, 3))


def example():
    F = tensor({t: s.Integer(t == (0, 1, 2)) for t in TRIPLES})
    H, lam = s.eye(3), s.I
    K = curvature(F, H)
    assert K == H and K == -lam**2*H
    Fc = [s.Matrix(3, 3, lambda i, j: F[a, i, j]) for a in range(3)]
    assert s.Matrix.hstack(symmetric_vector(H), *map(symmetric_vector, Fc)).rank() == 4

    def top(t):
        nz = t.count(0)
        if nz >= 2:
            return s.Integer(0)
        if nz == 1:
            q = t.index(0)
            u = t[q+1:] + t[:q]
            u = tuple(i-1 for i in u)
            return F[u]+lam*epsilon(u)
        i,j,k,l = (a-1 for a in t)
        return ((fcol(F,i,j).T*H*fcol(F,k,l))[0]
                +(fcol(F,i,l).T*H*fcol(F,j,k))[0]
                -(fcol(F,i,k).T*H*fcol(F,j,l))[0])

    words = list(product(range(4), repeat=4))
    assert all(zero(top(w)-top(w[1:]+w[:1])) for w in words)
    M = s.Matrix(16, 16, lambda a, b: top((a//4,a%4,b//4,b%4)))
    M13 = s.Matrix(4, 64, lambda a, b: top((a,b//16,(b//4)%4,b%4)))
    assert M.rank() == 6 and M13.rank() == 4
    R = s.zeros(16, 6)
    for a, (j, k) in enumerate([(2,3),(3,1),(1,2)]):
        R[4*j+k,a] = 1
        R[4*k+j,a] = -s.I
        i = a+1
        R[i,a+3] = R[4*i,a+3] = 1
        R[4*j+k,a+3] = R[4*k+j,a+3] = 1
    assert R.rank() == 6 and R.row_join(M).rank() == 6
    print('PASS: h=0, H=K=I, lambda=i gives cyclic rank (4,6,4)')
    print('PASS: relation plane equals the explicit quantum Ore presentation')

    # B: yz=i zy, zx=i xz, xy=i yx.  Normal order x<y<z.
    rules = {(1,0): -s.I, (2,0): s.I, (2,1): -s.I}
    def normal_word(word):
        word, coeff = list(word), s.Integer(1)
        for _ in range(len(word)**2+1):
            for a in range(len(word)-1):
                if word[a] > word[a+1]:
                    coeff *= rules[word[a],word[a+1]]
                    word[a],word[a+1] = word[a+1],word[a]
                    break
            else:
                return tuple(word), s.expand(coeff)
        raise AssertionError('normal form did not terminate')

    deltas = {a: {(j,k): -1, (k,j): -1}
              for a,(j,k) in enumerate([(1,2),(2,0),(0,1)])}
    def delta_normal(poly):
        result = {}
        for word, value in poly.items():
            for pos, letter in enumerate(word):
                for replacement, v in deltas[letter].items():
                    nw, nc = normal_word(word[:pos]+replacement+word[pos+1:])
                    result[nw] = s.expand(result.get(nw,0)+value*(-1)**pos*v*nc)
        return {w:c for w,c in result.items() if not zero(c)}
    for j,k in [(1,2),(2,0),(0,1)]:
        assert not delta_normal({(j,k): 1, (k,j): -s.I})
    print('PASS: sigma=-I and delta(x_i)=-(x_j x_k+x_k x_j) preserve all B relations')


if __name__ == '__main__':
    universal_identity()
    example()
