#!/usr/bin/env python3
"""All-parameter controls for the twelve unipotent rows of the b^2 CY base."""
import argparse
import hashlib
from itertools import combinations, permutations, product
import json
from pathlib import Path
import time

import sympy as s
from verify_quantum_unipotent_lifts import tensor_apply
from verify_central_bc_unipotent_lifts import block, flattened

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/central_square_unipotent_lifts.json'
I2, I4, Z = s.eye(2), s.eye(4), s.zeros(2)
N = s.Matrix([[0, 1], [0, 0]])
E11, E21 = s.Matrix([[1, 0], [0, 0]]), s.Matrix([[0, 0], [1, 0]])
D = s.Symbol('d', nonzero=True)


def base_relations():
    r = s.zeros(16, 6)
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        r[4*i+j, k], r[4*j+i, k] = 1, -1
    r[0, 5] = -1
    return r


def errors(matrix):
    result = list(matrix[0, :]-matrix[14, :])
    for i in (1, 2, 3):
        result += list(matrix[5*i, :])
    for i, j in combinations(range(4), 2):
        result += list(matrix[4*i+j, :]+matrix[4*j+i, :])
    return [s.cancel(c) for c in result if s.cancel(c) != 0]


def base_top():
    result = {}
    for word in permutations(range(4)):
        inversions = sum(word[i] > word[j] for i, j in combinations(range(4), 2))
        result[word] = s.Integer((-1)**inversions)
    result.update({(0, 0, 0, 1): -s.S.One, (0, 0, 1, 0): s.S.One,
                   (0, 1, 0, 0): -s.S.One, (1, 0, 0, 0): s.S.One})
    return result


def lie_rank(g, expected):
    aa, hh, dd = s.symbols('a h e')
    yy, tt = s.symbols('y:4'), s.symbols('t:4')
    y = s.Matrix(2, 2, yy)
    x = block(s.Matrix([[aa, hh], [0, dd]]), s.Matrix(2, 2, tt), y)
    variables = (aa, hh, dd)+yy+tt
    matrix, _ = s.linear_eq_to_matrix(list(x*g-g*x)+[s.trace(y)-2*aa], variables)
    _, cols = matrix.rref()
    rank = len(cols)
    assert len(variables)-rank == expected
    c = matrix[:, cols]
    _, rows = c.T.rref()
    minor = matrix[list(rows), list(cols)]
    determinant = s.factor(minor.det())
    assert all(len(s.Poly(p, D).terms()) == 1 for p in s.fraction(determinant))
    coefficients = minor.inv()*matrix[list(rows), :]
    assert (c*coefficients-matrix).applyfunc(s.cancel) == s.zeros(*matrix.shape)
    assert all(len(s.Poly(s.fraction(s.cancel(v))[1], D).terms()) == 1 for v in coefficients)
    return {'dimension': expected, 'constraint_rank': rank, 'nonzero_minor': str(determinant),
            'all_denominators_supported_at_d0': True}


def verify(write=False):
    start = time.monotonic()
    rb, wb = base_relations(), base_top()
    assert flattened(wb).rank() == 6 and not errors(flattened(wb))
    values = [wb.get(w, 0) for w in product(range(4), repeat=4)]
    assert s.Matrix(4, 64, values).rank() == s.Matrix(64, 4, values).rank() == 4
    data = [(0, 0, Z, [0, 0, 0, 0], 10, 1),
            (0, 0, E11, [1, 0, 0, 0], 8, 1),
            (0, 0, E21, [1, 0, 0, 0], 7, 1),
            (0, 0, I2, [2, 0, 0, 0], 6, 1),
            (0, 1, Z, [1, 0, 0, 0], 6, 2),
            (0, 1, D*E11, [2, 1, 0, 0], 6, 1),
            (0, 1, E21, [2, 1, 0, 0], 4, 2),
            (1, 0, Z, [1, 0, 0, 0], 7, 1),
            (1, 0, E21, [2, 1, 0, 0], 5, 1),
            (1, 1, Z, [2, 0, 0, 0], 5, 2),
            (1, 1, D*E11, [2, 1, 0, 0], 5, 1),
            (1, 1, D*E21, [3, 2, 1, 0], 4, 1)]
    reports, gs = [], []
    for f, e, c, ranks, dimension, components in data:
        g = block(I2+f*N, c, I2+e*N)
        n = g-I4
        h = I4+n/4-3*n**2/32+7*n**3/128
        hi = I4-n/4+5*n**2/32-15*n**3/128
        assert h**4 == g and h*hi == I4 and n**4 == s.zeros(4)
        assert [(n**j).rank() for j in range(1, 5)] == ranks
        assert not errors(s.kronecker_product(h, h)*rb)
        assert tensor_apply([h]*4, wb) == wb
        wa = tensor_apply([h**3, h**2, h, I4], wb)
        rotated = {w[-1:]+w[:-1]: a for w, a in wa.items()}
        action = tensor_apply([g, I4, I4, I4], rotated)
        assert all(s.cancel(action.get(w, 0)+wa.get(w, 0)) == 0 for w in set(action) | set(wa))
        assert not errors(s.kronecker_product(I4, h)*flattened(wa))
        reports.append({'f': f, 'e': e, 'C': str(c), 'nilpotent_power_ranks': ranks,
                        'centralizer': lie_rank(g, dimension), 'component_order': components})
        gs.append(g)
    a, d0, r = s.symbols('a d0 r', nonzero=True)
    h, t, x, y, w = s.symbols('h t x y w')
    arbitrary_t = s.Matrix(2, 2, s.symbols('z:4'))
    a_general = s.Matrix([[a, h], [0, d0]])
    a_jordan = s.Matrix([[a, h], [0, a]])
    m_charts = [s.Matrix([[r, t], [x, (a*a+t*x)/r]]), s.Matrix([[0, r], [-a*a/r, t]])]
    templates = [(0, block(a_general, arbitrary_t, m)) for m in m_charts]
    templates += [(1, block(a_general, arbitrary_t, s.Matrix([[a, 0], [t, a]]))),
                  (2, block(s.diag(a, d0), arbitrary_t, s.Matrix([[d0, 0], [t, a*a/d0]]))),
                  (3, block(a_jordan, arbitrary_t, a_jordan))]
    yy = s.Matrix([x, y])
    for epsilon in (-1, 1):
        m = s.Matrix([[epsilon*a, t], [0, epsilon*a]])
        templates.append((4, block(a_general, s.zeros(2, 1).row_join(yy), m)))
        templates.append((6, block(s.diag(a, epsilon*a), s.Matrix([0, t]).row_join(yy), m)))
    templates.append((5, block(a_general, s.Matrix([t*D, 0]).row_join(yy), s.Matrix([[a, t], [0, a]]))))
    for m in m_charts:
        templates.append((7, block(a_jordan, s.Matrix([[x, y], [0, 0]]), m)))
    templates.append((8, block(a_jordan, s.Matrix([[x, y], [h, 0]]), s.Matrix([[a, 0], [t, a]]))))
    for epsilon in (-1, 1):
        templates.append((9, block(a_jordan, s.Matrix([[w, y], [0, w]]),
                                   s.Matrix([[epsilon*a, t], [0, epsilon*a]]))))
    templates.append((10, block(a_jordan, s.Matrix([[w+t*D, y], [0, w]]), s.Matrix([[a, t], [0, a]]))))
    templates.append((11, block(a_jordan, s.Matrix([[w, y], [h*D, w]]), a_jordan)))
    assert len(templates) == 17
    for index, p in templates:
        assert (p*gs[index]-gs[index]*p).applyfunc(s.cancel) == s.zeros(4)
        assert s.cancel(p.det()) != 0
        assert not errors(s.kronecker_product(p, p)*rb)
    # The same genuine automorphism implements all three parameter signs.
    flip = s.diag(1, 1, -1, -1)
    assert not errors(s.kronecker_product(flip, flip)*rb)
    for index in (5, 10, 11):
        assert flip*gs[index] == gs[index].subs(D, -D)*flip
        assert flip*gs[index] != gs[index]*flip
    for index in (4, 9):
        assert flip*gs[index] == gs[index]*flip
    # Exact actions on the Sylvester cokernel; these are the orbit invariants.
    c1, c2, c3, c4 = s.symbols('c1 c2 c3 c4')
    c_general = s.Matrix([[c1, c2], [c3, c4]])
    for epsilon in (-1, 1):
        p = epsilon*a
        m = s.Matrix([[p, t], [0, p]])
        out = (a_jordan*c_general+arbitrary_t*N-N*arbitrary_t)*m.inv()
        assert s.cancel(out[1, 0]-epsilon*c3) == 0
        assert s.cancel(s.trace(out)-epsilon*s.trace(c_general)-(h/p-a*t/p**2)*c3) == 0
        ell = s.Matrix([D, 0])
        assert a_general*ell/p == epsilon*ell
    # Every invertible C in the (0,0) case is actually conjugate to I.
    determinant = s.factor(c_general.det())
    normalization_a = s.diag(1, 1/determinant)
    normalization_m = normalization_a*c_general
    assert s.cancel(normalization_m.det()) == 1
    assert (normalization_a*c_general*normalization_m.inv()).applyfunc(s.cancel) == I2
    paths = ['research/proofs/SCALAR_LARGE_COMMUTATORS.tex', 'research/proofs/UNIPOTENT_UNTWIST.tex']
    result = {'status': 'EXACT_CENTRAL_SQUARE_ALL_UNIPOTENT_LIFTS',
              'pinned_dependencies': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
              'base_top': 'alternating0123 -0001 +0010 -0100 +1000; ranks4,6,4',
              'twelve_normal_form_rows': reports, 'all_centralizer_charts_checked': len(templates),
              'three_parameter_families': 'nonzero d modulo sign, independently in rows5,10,11',
              'parameter_sign_conjugator': str(flip), 'extra_component_at_zero': [4, 9],
              'Sylvester_cokernel_actions': ['f0e1: first coordinate on b-line modulo sign',
                                            'f1e1: lower-left modulo sign; trace shifted by lower-left'],
              'limits': ['Orbit exhaustivity and group-component completeness are the written proof.',
                         'Full AS4 coverage and other semisimple bases remain open.']}
    if write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print('PASS all12 b^2 unipotent rows,17 full-centralizer charts, uniform ranks, exact twists and all parameter signs;',
          round(time.monotonic()-start, 3), 'seconds', flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    verify(args.write)
