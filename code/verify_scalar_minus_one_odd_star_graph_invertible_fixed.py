"""All closed points on the diagonal stabilizer locus away from A=0."""

from itertools import product

import sympy as sp

from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions
from verify_scalar_minus_one_odd_star_graph_invertible_orbits import cyclic_tensor

h, c = sp.symbols('h c')
words = [u+v for u, v in product('xyzt', repeat=2)]


def relations(A, c, j, s):
    g = -j-s
    return [
        {'xy':1, 'zt':s}, {'yx':1, 'tz':-s},
        {'xz':1, 'zx':-1, 'zt':g, 'tz':-g},
        {'xt':1, 'tx':1, 'yz':c, 'zy':-c},
        {'yt':1, 'ty':1, 'zt':-c*s, 'tz':c*s},
        {'xx':A, 'yy':c, 'yz':-c, 'zy':c, 'zz':1, 'tt':j}]


def native_relations():
    A = sp.Symbol('A')
    j, s = (c-1)/(A*c), 1/(c*(A-c))
    tensor = cyclic_tensor(A, 0, c, 0, sp.eye(2), j, 0, -s-j)
    rows = sp.Matrix([[r.get(w, 0) for r in relations(A,c,j,s)] for w in words])
    pivots = [words.index(w) for w in ('xy','yx','xz','xt','yt','xx')]
    coeff = sp.diag(1,1,1,1,1,1/A)*tensor[pivots, :]
    assert (tensor-rows*coeff).applyfunc(sp.cancel).is_zero_matrix
    A0 = c-1
    assert dimensions(relations(A0,c,1/c,-1/c), [c], 4) == [1,4,10,20,36]


def localized_rank(M, expected, inverted):
    """Schur complement elimination with pivots invertible on the whole chart."""
    def unit(value):
        return value != 0 and all(factor in inverted for factor, _ in
                                  sp.factor_list(value.as_numer_denom()[0])[1])

    M = M.applyfunc(sp.factor)
    for step in range(expected):
        choices = [(sp.count_ops(value), i, j) for i in range(M.rows) for j in range(M.cols)
                   if unit(value := M[i,j])]
        if not choices:
            # In the last rank-one block the entries jointly suffice when
            # their common zero locus lies in an inverted divisor.
            assert step+1 == expected and M.rank() == 1
            residuals = [sp.prod(f**e for f,e in sp.factor_list(value.as_numer_denom()[0])[1]
                                 if f not in inverted) for value in M if value]
            variables = sorted(set.union(*(f.free_symbols for f in inverted)), key=str)
            ideal = sp.groebner(residuals, *variables, domain=sp.QQ)
            assert any(ideal.reduce(f)[1] == 0 for f in inverted)
            return
        _, i, j = min(choices)
        rows = [r for r in range(M.rows) if r != i]
        cols = [k for k in range(M.cols) if k != j]
        M = (M.extract(rows,cols)-M[rows,j]*M[i,cols]/M[i,j]).applyfunc(sp.factor)
    assert not any(M)


def filtration(second):
    x, y, z, t = sp.eye(4).columnspace()
    A = h**2*(c-1)/c**2 if second else -h**2
    j, s = (c-1)/(A*c), 1/(c*(A-c))
    inverted = set()
    for value in [h,c,c-1,A-c,A-c+1]:
        inverted.update(f for f, _ in sp.factor_list(sp.cancel(value).as_numer_denom()[0])[1])
    R = [sp.Matrix(4,4,[r.get(w,0) for w in words]) for r in relations(A,c,j,s)]

    def left(v):
        return sp.Matrix.vstack(*(v.T*M for M in R))
    def right(v):
        return sp.Matrix.vstack(*(v.T*M.T for M in R))
    if second:
        v, w = y+h*t, y-h*t
        line2, added, added2 = v, t, c*x/h+y+z
        other, more, next_hyperplane = (x,z), z, (x,z,y)
    else:
        v, w = x+h*z, x-h*z
        line2, added, added2 = w, z, x/h**2-y/(c*h)+t
        other, more, next_hyperplane = (y,t), y, (y,t,z)

    for line, annihilator in [(v,w if second else v), (w,v if second else w)]:
        localized_rank(left(line), 3, inverted)
        localized_rank(right(line), 3, inverted)
        assert (left(line)*annihilator).applyfunc(sp.cancel).is_zero_matrix

    for line, extra, successor in ((v,added,(line2,added2)), (line2,added2,other)):
        localized_rank(left(line).row_join(left(extra)), 5, inverted)
        localized_rank(right(line).col_join(right(extra)), 4, inverted)
        image = left(line).row_join(left(extra)*sp.Matrix.hstack(*successor))
        localized_rank(image, 3, inverted)

    plane = left(v).row_join(left(added))
    localized_rank(plane.row_join(left(more)), 6, inverted)
    image = plane.row_join(left(more)*sp.Matrix.hstack(*next_hyperplane))
    localized_rank(image, 5, inverted)


if __name__ == '__main__':
    native_relations()
    filtration(False)
    filtration(True)
    print('PASS native relations, quartic boundary and uniform four-plane filtration on the fixed locus')
