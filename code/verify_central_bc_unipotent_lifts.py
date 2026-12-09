#!/usr/bin/env python3
"""Exact tensor, conjugator, and full-stabilizer controls for the CY bc base."""
import argparse
import hashlib
from itertools import combinations, permutations, product
import json
from pathlib import Path
import time

import sympy as s
from verify_quantum_unipotent_lifts import tensor_apply

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/central_bc_unipotent_lifts.json'
I2, I4 = s.eye(2), s.eye(4)
ZERO = s.zeros(2)
N2 = s.Matrix([[0, 1], [0, 0]])
J = I2+N2
SWAP = s.Matrix([[0, 1], [1, 0]])
D = s.Symbol('d', nonzero=True)


def block(l, t, m):
    return l.row_join(t).col_join(ZERO.row_join(m))


def base_relations():
    r = s.zeros(16, 6)
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        r[4*i+j, k], r[4*j+i, k] = 1, -1
    r[1, 5] = -1  # uv-vu-bc
    return r


def relation_errors(matrix):
    errors = list(matrix[0, :])+list(matrix[5, :])+list(matrix[10, :])+list(matrix[15, :])
    for i, j in combinations(range(4), 2):
        row = matrix[4*i+j, :]+matrix[4*j+i, :]
        if (i, j) == (0, 1):
            row -= matrix[14, :]
        errors += list(row)
    return [s.cancel(c) for c in errors if s.cancel(c) != 0]


def base_top():
    w = {}
    for word in permutations(range(4)):
        inversions = sum(word[i] > word[j] for i, j in combinations(range(4), 2))
        w[word] = s.Integer((-1)**inversions)
    w[0, 1, 0, 1] = -s.S.One
    w[1, 0, 1, 0] = s.S.One
    return w


def flattened(w):
    return s.Matrix(16, 16, lambda i, j: w.get((i//4, i % 4, j//4, j % 4), 0))


def centralizer_dimension(g, expected):
    a, b = s.symbols('a b')
    yy = s.symbols('y:4')
    tt = s.symbols('t:4')
    y, t = s.Matrix(2, 2, yy), s.Matrix(2, 2, tt)
    x = block(s.diag(a, b), t, y)
    variables = (a, b)+yy+tt
    equations = list(x*g-g*x)+[s.trace(y)-a-b]
    matrix, _ = s.linear_eq_to_matrix(equations, variables)
    _, cols = matrix.rref()
    rank = len(cols)
    assert len(variables)-rank == expected
    c = matrix[:, cols]
    _, rows = c.T.rref()
    square = matrix[list(rows), list(cols)]
    determinant = s.factor(square.det())
    num, den = s.fraction(determinant)
    assert len(s.Poly(num, D).terms()) == 1 and len(s.Poly(den, D).terms()) == 1
    coefficients = square.inv()*matrix[list(rows), :]
    assert (c*coefficients-matrix).applyfunc(s.cancel) == s.zeros(*matrix.shape)
    for entry in coefficients:
        denominator = s.fraction(s.cancel(entry))[1]
        assert len(s.Poly(denominator, D).terms()) == 1
    return {'dimension': expected, 'linear_constraint_rank': rank,
            'nonzero_minor': str(determinant), 'all_parameter_denominators_supported_at_d0': True}


def verify(write=False):
    start = time.monotonic()
    rb, wb = base_relations(), base_top()
    fb = flattened(wb)
    assert fb.rank() == 6 and not relation_errors(fb)
    assert s.Matrix(4, 64, [wb.get(w, 0) for w in product(range(4), repeat=4)]).rank() == 4
    assert s.Matrix(64, 4, [wb.get(w, 0) for w in product(range(4), repeat=4)]).rank() == 4
    data = [('I_zero', I2, ZERO, [0, 0, 0], 9, 2),
            ('I_isotropic_rank1', I2, s.Matrix([[1, 0], [0, 0]]), [1, 0, 0], 7, 1),
            ('I_nonisotropic_rank1', I2, s.Matrix([[1, 0], [1, 0]]), [1, 0, 0], 6, 2),
            ('I_invertible', I2, s.diag(1, D), [2, 0, 0], 6, 1),
            ('J_zero', J, ZERO, [1, 0, 0], 5, 2),
            ('J_isotropic', J, s.Matrix([[1, 0], [0, 0]]), [2, 1, 0], 4, 1),
            ('J_nonisotropic', J, s.Matrix([[1, 0], [D, 0]]), [2, 1, 0], 4, 2)]
    reports = []
    for name, u, c, ranks, dimension, components in data:
        g = block(I2, c, u)
        n = g-I4
        h = I4+n/4-3*n**2/32
        hi = I4-n/4+5*n**2/32
        assert n**3 == s.zeros(4) and h**4 == g and h*hi == I4
        assert [(n**a).rank() for a in (1, 2, 3)] == ranks
        assert not relation_errors(s.kronecker_product(h, h)*rb)
        assert tensor_apply([h]*4, wb) == wb
        wa = tensor_apply([h**3, h**2, h, I4], wb)
        rotated = {w[-1:]+w[:-1]: a for w, a in wa.items()}
        action = tensor_apply([g, I4, I4, I4], rotated)
        assert all(s.cancel(action.get(w, 0)+wa.get(w, 0)) == 0 for w in set(action) | set(wa))
        assert not relation_errors(s.kronecker_product(I4, h)*flattened(wa))
        ra = s.kronecker_product(I4, hi)*rb
        assert s.kronecker_product(I4, h)*ra == rb
        reports.append({'case': name, 'U': str(u), 'C': str(c), 'nilpotent_power_ranks': ranks,
                        'centralizer': centralizer_dimension(g, dimension), 'component_order': components})
    # Symbolic full-group charts in every row of the centralizer table.
    a, e, r = s.symbols('a e r', nonzero=True)
    x, t, y1, y2 = s.symbols('x t y1 y2')
    arbitrary_t = s.Matrix(2, 2, s.symbols('h:4'))
    y = s.Matrix([y1, y2])
    templates = []
    for l in (s.diag(a, e), s.Matrix([[0, a], [e, 0]])):
        for m in (s.Matrix([[r, t], [x, (a*e+t*x)/r]]),
                  s.Matrix([[0, r], [-a*e/r, t]])):
            templates.append((0, block(l, arbitrary_t, m)))
    templates.append((1, block(s.diag(a, e), arbitrary_t, s.Matrix([[a, 0], [t, e]]))))
    for l in (a*I2, a*SWAP):
        templates.append((2, block(l, arbitrary_t, s.Matrix([[a, 0], [t, a]]))))
    templates.append((3, block(s.diag(a, e), arbitrary_t, s.diag(a, e))))
    m = s.Matrix([[a, t], [0, a]])
    for l in (s.diag(a*r, a/r), s.Matrix([[0, a*r], [a/r, 0]])):
        templates.append((4, block(l, s.zeros(2, 1).row_join(y), m)))
    ell = s.Matrix([1, 0])
    templates.append((5, block(a*I2, (t*ell).row_join(y), m)))
    ell = s.Matrix([1, D])
    for l in (a*I2, a*s.Matrix([[0, 1/D], [D, 0]])):
        templates.append((6, block(l, (t*ell).row_join(y), m)))
    for index, p in templates:
        g = block(I2, data[index][2], data[index][1])
        assert (p*g-g*p).applyfunc(s.cancel) == s.zeros(4)
        assert s.cancel(p.det()) != 0
        assert not relation_errors(s.kronecker_product(p, p)*rb)
    # The involution changes det C's sign, rather than centralizing it.
    c = s.diag(1, D)
    conjugator = block(SWAP, ZERO, s.Matrix([[0, D], [-1/D, 0]]))
    assert not relation_errors(s.kronecker_product(conjugator, conjugator)*rb)
    assert conjugator*block(I2, c, I2) == block(I2, s.diag(1, -D), I2)*conjugator
    forbidden = block(SWAP, ZERO, c.inv()*SWAP*c)
    assert forbidden*block(I2, c, I2) == block(I2, c, I2)*forbidden
    assert relation_errors(s.kronecker_product(forbidden, forbidden)*rb), 'missing determinant condition not detected'
    # C's first column has an exact quadratic invariant when U=J.
    z1, z2, z3, z4 = s.symbols('z1 z2 z3 z4')
    general_c = s.Matrix([[z1, z3], [z2, z4]])
    for l in (s.diag(a*r, a/r), s.Matrix([[0, a*r], [a/r, 0]])):
        transformed = (l*general_c+arbitrary_t*N2)*m.inv()
        assert s.cancel(transformed[0, 0]*transformed[1, 0]-z1*z2) == 0
    paths = ['research/proofs/SCALAR_LARGE_COMMUTATORS.tex', 'research/proofs/UNIPOTENT_UNTWIST.tex']
    result = {'status': 'EXACT_CENTRAL_BC_ALL_UNIPOTENT_LIFTS',
              'pinned_dependencies': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
              'base_top': 'alternating0123 -0101 +1010; flattening ranks4,6,4',
              'seven_normal_form_rows': reports, 'all_symbolic_centralizer_charts_checked': len(templates),
              'invertible_C_parameter': 'nonzero d modulo sign',
              'J_nonisotropic_parameter': 'nonzero d, no identification',
              'explicit_sign_conjugator': str(conjugator), 'nonautomorphism_centralizer_control': 'REJECTED',
              'limits': ['The written proof establishes orbit exhaustivity and all centralizer components.',
                         'The b^2 base and other nonquantum bases remain separate obligations.']}
    if write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print('PASS all7 CY-bc unipotent rows, exact cyclic/twist tensors, uniform centralizer ranks,',
          len(templates), 'full-group charts and determinant rejection;', round(time.monotonic()-start, 3), 'seconds', flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    verify(args.write)
