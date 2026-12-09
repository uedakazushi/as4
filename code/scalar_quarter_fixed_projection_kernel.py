"""Reconstruct the entire scalar-i cyclic space for a fixed rational projection.

This is linear algebra only: no rank-six or AS-regularity assertion is made.
Tensor and coefficient conventions are checked in all 256 tensor coordinates.
"""
from functools import lru_cache
from itertools import combinations, product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_cy_three_commutators_reduction import Y, tensor_quad
from verify_scalar_large_commutators import K as WEDGES

PAIRS = list(combinations(range(12), 2))
WORDS = list(product(range(4), repeat=4))
LOOKUP = {word: j for j, word in enumerate(WORDS)}
LEFT = [LOOKUP[word[1:] + word[:1]] for word in WORDS]
RIGHT = [LOOKUP[word[-1:] + word[:-1]] for word in WORDS]
REVLEFT = [LOOKUP[word[::-1][1:] + word[::-1][:1]] for word in WORDS]


def reconstruct(quadrics, bordered=True):
    assert len(quadrics) == 6
    frame = s.Matrix.hstack(*[tensor_quad(q) for q in quadrics],
                           *[s.I * q for q in WEDGES])
    assert frame.rank() == 12
    tensors = s.Matrix.hstack(*[
        s.kronecker_product(frame[:, i], frame[:, j])
        - s.kronecker_product(frame[:, j], frame[:, i])
        for i, j in PAIRS])
    constraints = tensors[RIGHT, :] + s.I * tensors
    rational = constraints.applyfunc(s.re)
    assert constraints == rational - s.I * rational[REVLEFT, :]
    # REVLEFT is an involution, so I-i*REVLEFT is invertible over Q(i).
    assert [REVLEFT[REVLEFT[j]] for j in range(256)] == list(range(256))
    dm = DomainMatrix.from_Matrix(rational).convert_to(s.QQ)
    rank = len(dm.rref()[1])
    kernel = dm.nullspace().transpose().to_Matrix()
    assert kernel.cols == 66 - rank
    free = kernel.T.rref()[1]
    kernel = kernel * kernel[list(free), :].inv()
    assert kernel[list(free), :] == s.eye(kernel.cols)
    assert rational * kernel == s.zeros(256, kernel.cols)
    # A second convention check uses the independent left-row equation.
    assert (tensors + s.I * tensors[LEFT, :]) * kernel == s.zeros(256, kernel.cols)
    symbols = s.symbols('v:' + str(kernel.cols))
    polynomial_ring, *variables = ring(symbols, s.QQ)
    coefficient = [[polynomial_ring.zero for _ in range(12)] for _ in range(12)]
    for row, (i, j) in enumerate(PAIRS):
        value = sum((polynomial_ring.domain.from_sympy(kernel[row, k]) * variables[k]
                     for k in range(kernel.cols)), polynomial_ring.zero)
        coefficient[i][j], coefficient[j][i] = value, -value

    @lru_cache(None)
    def pf(indices):
        if not indices:
            return polynomial_ring.one
        return sum(((-1 if j % 2 == 0 else 1) * coefficient[indices[0]][indices[j]]
                    * pf(indices[1:j] + indices[j + 1:])
                    for j in range(1, len(indices))), polynomial_ring.zero)

    pf_ss = pf(tuple(range(6)))
    borders = [pf(tuple(range(6)) + (i, j)).as_expr()
               for i, j in combinations(range(6, 12), 2)] if bordered else []
    return {'frame': frame, 'tensor_columns': tensors, 'kernel': kernel,
            'constraint_rank': rank, 'free_rows': list(free),
            'symbols': symbols, 'coefficient_matrix': coefficient,
            'SS_Pfaffian': pf_ss.as_expr(), 'bordered_constraints': borders,
            'pfaffian_function': pf, 'polynomial_ring': polynomial_ring}
