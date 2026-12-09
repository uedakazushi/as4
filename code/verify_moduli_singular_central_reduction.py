#!/usr/bin/env python3
"""Exact finite checks for the singular central-reduction proposition.

All-degree and all-coefficient statements are proved in the manuscript proposition
prop:moduli-singular-central-reduction.
This script independently checks rank C, its augmented matrix, the four
z-multiplication ranks, the horizontal two-relation pencil, and the seven
input Gram cover on existing exact r=0,1,2 examples. It does not infer
Koszulness or AS regularity from these finite checks.
"""
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys
import json
import sympy as s

from verify_moduli_singular_schur_candidate import candidate, rank_three_candidate
from verify_moduli_two_square_boundary import family, exact_top


def check(name, M, expected_r):
    pairs = list(combinations_with_replacement(range(3), 2))
    f = lambda i, j: s.Matrix([
        (M[a+1, 4*(i+1)+j+1]+M[a+1, 4*(j+1)+i+1])/2
        for a in range(3)])
    g = s.Matrix([M[0, i+1] for i in range(3)])
    P = s.Matrix(3, 3, lambda i, j: M[0, 4*(i+1)+j+1])
    C = s.Matrix.hstack(g, *[f(i, j) for i, j in pairs])
    C_hat = C.col_join(s.Matrix([[M[0, 0]]+[P[i, j] for i, j in pairs]]))
    U = M[:, [1, 2, 3]]
    p = M[:, 0]
    V = s.Matrix.hstack(*[(M[:, 4*i+j]-M[:, 4*j+i])/2
                         for i, j in [(2,3), (3,1), (1,2)]])
    zL = s.Matrix.hstack(p, U)
    assert C.rank() == expected_r
    assert C_hat.rank() == expected_r+1
    assert zL.rank() == 4
    assert s.Matrix.hstack(U, V).rank() == 3+expected_r
    assert s.Matrix.hstack(U, V, p).rank() == 4+expected_r
    assert s.Matrix.hstack(zL, V).rank()-zL.rank() == expected_r
    # The z:E2 -> E3 rank is the transpose rank; z:E3 -> E4 is nonzero.
    assert M[:, [0,1,2,3]].T.rank() == 4
    assert M[0, :].rank() == 1
    R = M[:, M.rref()[1]]
    assert R.shape == (16, 6)
    proj = R.extract([0,1,2,3], range(6))
    assert proj.rank() == 4
    H = R*s.Matrix.hstack(*proj.nullspace())
    assert H.shape == (16, 2)
    assert all(H[4*i+j, k] == 0 for i, j, k in product(range(4), range(4), range(2))
               if i == 0 or j == 0)
    skew = s.Matrix(3, 2, lambda a, k:
                    H[4*[(2,3),(3,1),(1,2)][a][0]+[(2,3),(3,1),(1,2)][a][1], k]
                    -H[4*[(2,3),(3,1),(1,2)][a][1]+[(2,3),(3,1),(1,2)][a][0], k])
    assert skew.rank() == expected_r
    inputs = s.zeros(16, 7)
    for i in range(3): inputs[i+1, i] = 1
    for j, (a,b) in enumerate([(2,3),(3,1),(1,2)]):
        inputs[4*a+b, j+3] = s.Rational(1,2)
        inputs[4*b+a, j+3] = -s.Rational(1,2)
    inputs[0,6] = 1
    D_hat = inputs.T*M*inputs
    if expected_r == 2:
        assert D_hat.rank() == 6
        from itertools import combinations
        good = next(J for J in combinations(range(7),6) if D_hat.extract(J,J).det())
        determinant = str(D_hat.extract(good,good).det())
    else:
        good, determinant = None, None
    return {'name':name, 'r':expected_r, 'rank_augmented_C':C_hat.rank(),
            'z_multiplication_ranks':[1,4,4,1],
            'central_quotient_hilbert':[1,3,2],
            'horizontal_relation_dimension':2, 'horizontal_skew_rank':skew.rank(),
            'rank_seven_input_Gram':D_hat.rank(),
            'six_input_minor':good, 'minor_determinant':determinant}


if __name__ == '__main__':
    two = exact_top(family(*map(s.Rational, [1,2,3,5,7])))[1]
    rank_zero, _ = rank_three_candidate()
    rank_two, _ = candidate()
    results = [check('three_square_seed',rank_zero,0),
               check('two_square_transverse',two,1),
               check('rank_five_nonkoszul_candidate',rank_two,2)]
    print(json.dumps({'status':'PASS','field':'QQ','samples':results,
                      'scope':'Finite exact checks only; universal arguments are in the manuscript proposition.'},indent=2))
