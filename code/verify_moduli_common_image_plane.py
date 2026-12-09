"""Short common-image plane: pure-square test and exact scalar rank-six charts."""
from itertools import product

import sympy as sp

from verify_moduli_short_unipotent_spaces import cyclic_basis, stacked_actions, unit


X, Y, B, A = range(4)
GENERATORS = (unit(A, X), unit(A, Y))
WORDS = list(product(range(4), repeat=4))


def vectors(basis):
    return sp.Matrix(256, len(basis), lambda i, j: basis[j].get(WORDS[i], 0))


def to_tensor(vector):
    return {WORDS[i]: value for i, value in enumerate(vector) if value}


def invariants(basis):
    if not basis:
        return []
    return [to_tensor(vectors(basis)*v) for v in stacked_actions(basis, GENERATORS).nullspace()]


def counts(word):
    return sum(i in (X, Y) for i in word), word.count(B)


def norm(tensor):
    first = min(tensor)
    return {w: sp.cancel(v/tensor[first]) for w, v in tensor.items()}


def act(tensor, target, source):
    return to_tensor(stacked_actions([tensor], [unit(target, source)]))


def general_support():
    for j in range(2, 5):
        for k in range(5-j):
            if j == 2 and k < 2:
                continue
            basis = [{w: 1} for w in WORDS if counts(w) == (j, k)]
            assert not invariants(basis)
    # With b in the last slot the three other positions form an alternating line.
    top = invariants([{w: 1} for w in WORDS if counts(w) == (2, 1) and w[-1] == B])
    assert len(top) == 1 and len(top[0]) == 6
    for w, coeff in top[0].items():
        i, j, k, b = w
        assert top[0][j, i, k, b] == top[0][i, k, j, b] == -coeff


def scalar_chart(q):
    necklaces = cyclic_basis(q)
    blocks = {}
    for j in range(3):
        for k in range(5-j):
            sector = [v for v in necklaces if counts(next(iter(v))) == (j, k)]
            blocks[j, k] = invariants(sector)
    top, = blocks[2, 1]
    top = norm(top)
    pure = blocks[2, 0]
    # Contract on P tensor P. The aa coefficients must be alternating.
    contraction = sp.Matrix(4, len(pure), lambda i, j: pure[j].get((i//2, i%2, A, A), 0))
    assert contraction.rank() == len(pure)
    allowed = (sp.Matrix([[1,0,0,0],[0,1,1,0],[0,0,0,1]])*contraction).nullspace()
    shear = act(top, A, B)
    if shear:
        assert len(allowed) == 1
        assert sp.Matrix.hstack(vectors(pure)*allowed[0], vectors([shear])).rank() == 1
    else:
        assert not allowed

    # Choose templates with one x. The same basis with x replaced by y gives the other row.
    templates = []
    shear = act(top, B, Y)
    for k in range(4):
        sector = [v for v in necklaces if counts(next(iter(v))) == (1,k)
                  and X in next(iter(v))]
        block = invariants(sector)
        if shear and k == 2:
            assert set(map(counts, shear)) == {(1, 2)}
            columns = vectors([shear] + block).rref()[1]
            assert len(columns) == len(block) and columns[0] == 0
            block = [block[i-1] for i in columns[1:]]
        templates.extend(block)
    second = [{tuple(Y if i == X else i for i in w): c for w, c in t.items()}
              for t in templates]
    if shear:
        other = act(top, B, X)
        renamed = {tuple(Y if i == X else i for i in w): c for w, c in shear.items()}
        assert vectors([other, renamed]).rank() == 1
    lower = templates + second + [t for k in range(5) for t in blocks[0, k]]
    n = len(templates)
    variables = sp.symbols(f'v:{len(lower)}')
    base = vectors([top]).reshape(16, 16)
    matrix = base + (vectors(lower)*sp.Matrix(variables)).reshape(16, 16)
    pivots = base.rref()[1]
    assert len(pivots) == 6
    pivot_block = matrix.extract(pivots, pivots)
    determinant = sp.expand(pivot_block.det())
    assert determinant in (1,-1,sp.I,-sp.I)
    rest = [i for i in range(16) if i not in pivots]
    schur = (matrix.extract(rest, rest) - matrix.extract(rest, pivots)
             * pivot_block.inv() * matrix.extract(pivots, rest))
    equations = {sp.expand(entry) for entry in schur} - {0}
    ideal = sp.groebner(list(equations), *variables, extension=sp.I)
    for i in range(n):
        for j in range(i+1, n):
            minor = variables[i]*variables[n+j] - variables[j]*variables[n+i]
            assert ideal.reduce(minor)[1] == 0
    return n


if __name__ == '__main__':
    general_support()
    for q in (sp.S.NegativeOne, sp.S.One, sp.I):
        n = scalar_chart(q)
        print(f'q={q}: normalized one-letter coefficient matrix 2 x {n} has rank at most one')
    print('PASS common image plane; conjugation includes -i')
