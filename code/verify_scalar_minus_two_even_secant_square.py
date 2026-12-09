"""Exact four colon inclusions and unit minors for the binary four-cycle."""
from itertools import combinations

import sympy as sp


def data():
    a, b, c, h = variables = sp.symbols("a b c h")
    times = (sp.Integer(1), a, b, c)
    binary = ((0, h, 2), (0, 1, 2), (2*h, 1, 0), (2, 1, 0))
    forms = [sp.kronecker_product(sp.Matrix([[t*t, t], [t, 1]]),
                                  sp.Matrix([[f, g], [g, j]]))
             for t, (f, g, j) in zip(times, binary)]
    for i in (0, 2):
        skew = sp.zeros(4)
        skew[i, i+1], skew[i+1, i] = 1, -1
        forms.append(skew)
    lines = ((1, 0), (0, 1), (1, -h), (1, -1))

    def graph(i, j):
        x, y = lines[j]
        t = times[i-1]
        return sp.Matrix([x, y, -t*x, -t*y])

    planes = ((graph(1, 3), graph(1, 1)), (graph(4, 0), graph(2, 1)),
              (graph(4, 2), graph(1, 1)), (graph(1, 1), graph(2, 1)))
    partners = (graph(3, 3), graph(3, 0), graph(2, 2), graph(2, 1))
    units = [a, b, c, h, h-1] + [t-u for t, u in combinations(times, 2)]
    return variables, forms, planes, partners, units


def main():
    variables, forms, planes, partners, units = data()
    sample = dict(zip(variables, (2, 3, 4, 2)))

    def product(x):
        return sp.Matrix.vstack(*(x.T*f for f in forms)).applyfunc(sp.factor)

    def unit_pivot(matrix, rank):
        m = matrix.subs(sample)
        rows = m.T.rref()[1]
        cols = m.rref()[1]
        assert len(rows) == len(cols) == rank
        minor = matrix.extract(rows, cols)
        poly = sp.Poly(minor.det(method="domain-ge"), *variables)
        assert poly
        for gate in units:
            divisor = sp.Poly(gate, *variables)
            while poly.rem(divisor).is_zero:
                poly = poly.exquo(divisor)
        assert poly.total_degree() == 0
        return rows, cols, minor

    for i, ((x, y), p) in enumerate(zip(planes, partners)):
        mx, my = product(x), product(y)
        assert (mx*p).applyfunc(sp.factor).is_zero_matrix
        assert (product(p)*x).applyfunc(sp.factor).is_zero_matrix
        rows, cols, minor = unit_pivot(mx, 3)
        unit_pivot(product(p), 3)
        unit_pivot(mx.row_join(my), 5)
        for z in planes[(i+1) % 4]:
            w = (my*z).applyfunc(sp.factor)
            preimage = (minor.inv()*w.extract(rows, [0])).applyfunc(sp.factor)
            assert (mx[:, cols]*preimage-w).applyfunc(sp.factor).is_zero_matrix
    print("PASS: four exact plane colons, eight line ranks, four plane ranks")


if __name__ == "__main__":
    main()
