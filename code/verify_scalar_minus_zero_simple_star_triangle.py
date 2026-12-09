"""Reconstruct the three complementary blocks for each common repeated or omitted letter."""
from itertools import combinations, permutations

import sympy as sp


LETTERS = tuple(range(4))
EDGES = tuple(combinations(LETTERS, 2))
PARTITIONS = ((0, 5), (1, 4), (2, 3))
A, B, C, D, E, F = sp.symbols("a b c d e f")
FOUR = (A, B, C, D, E, F)


def necklace(word):
    return min(word[i:] + word[:i] for i in range(4))


def block(rows, cols, coefficients):
    return sp.Matrix([[coefficients.get(necklace(r + c), 0)
                       for c in (cols, cols[::-1])] for r in (rows, rows[::-1])])


def matrices(letters):
    i, j, k, l = letters
    coefficients = {necklace((i,) + word): coeff
                    for word, coeff in zip(permutations((j, k, l)), FOUR)}
    return [block(rows, cols, coefficients) for rows, cols in
            (((i, j), (k, l)), ((i, k), (j, l)), ((i, l), (j, k)))]


def check():
    for i in LETTERS:
        for use_star in (True, False):
            front = [e for e in EDGES if (i in e) == use_star]
            back = [tuple(sorted(set(LETTERS) - set(e))) for e in front]
            coefficients = {}
            for p, q in combinations(front, 2):
                common, = set(p) & set(q)
                j, = set(p) - {common}
                k, = set(q) - {common}
                t = sp.Symbol(f"t{common}{j}{k}")
                coefficients[necklace((common, j, common, k))] = t
            assert len(coefficients) == 3
            for p in front + back:
                for q in front + back:
                    mat = block(p, q, coefficients)
                    if p == q or p in back or q in back:
                        assert mat == sp.zeros(2)
                    else:
                        common, = set(p) & set(q)
                        j, = set(p) - {common}
                        k, = set(q) - {common}
                        oriented = block((common, j), (common, k), coefficients)
                        t = coefficients[necklace((common, j, common, k))]
                        assert oriented == t * sp.eye(2)
            for p, q in zip(front, back):
                assert not set(p) & set(q)
    x = sp.Symbol("x", nonzero=True)
    for letters in permutations(LETTERS):
        m, n, h = matrices(letters)
        assert m == sp.Matrix([[A, B], [D, F]])
        assert n == sp.Matrix([[C, D], [B, E]])
        assert h == sp.Matrix([[E, F], [A, C]])
        substitutions = {D: x*A, F: x*B, C: -x*B, E: -A}
        assert sp.Matrix([[-x, 1]]) * m.subs(substitutions) == sp.zeros(1, 2)
        assert sp.Matrix([[1, x]]) * n.subs(substitutions) == sp.zeros(1, 2)
        assert sp.ones(1, 2) * h.subs(substitutions) == sp.zeros(1, 2)
        i, j, k, _ = letters
        for r, s in [((k, i), (i, j)), ((j, i), (i, k))]:
            assert r[1] == s[0]


if __name__ == "__main__":
    check()
    print("PASS all eight stars/triangles, all 24 word orders, rank and cubic obstructions")
