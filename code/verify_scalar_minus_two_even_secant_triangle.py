"""Three plane colons for three pairwise intersecting binary quadrics."""
from itertools import combinations

import sympy as sp


def main():
    a, b, c, h, j = variables = sp.symbols("a b c h j")
    times = (1, a, b, c)
    gs = ((0, 1, 0), (2, 1, 0), (0, 1, 2), (1, h, j))
    rs = [sp.kronecker_product(sp.Matrix([[t*t, t], [t, 1]]),
                               sp.Matrix([[f, m], [m, g]]))
          for t, (f, m, g) in zip(times, gs)]
    for i in (0, 2):
        q = sp.zeros(4)
        q[i, i+1], q[i+1, i] = 1, -1
        rs.append(q)

    def point(t, i):
        x, y = ((1, 0), (0, 1), (1, -1))[i]
        return sp.Matrix([x, y, -t*x, -t*y])

    def mu(x):
        return sp.Matrix.vstack(*(x.T*q for q in rs))

    planes = ((point(c, 0), point(c, 1)), (point(1, 2), point(b, 1)),
              (point(c, 1), point(b, 1)))
    mates = (point(a, 0), point(c, 2), point(b, 1))
    units = (a, b, c, j, 2*h-j-1, *(t-u for t, u in combinations(times, 2)))
    sample = dict(zip(variables, (2, 3, 4, 2, 5)))

    def pivot(m, rank):
        rational = m.subs(sample)
        ii, jj = rational.T.rref()[1], rational.rref()[1]
        assert len(ii) == len(jj) == rank
        minor = m.extract(ii, jj)
        f = sp.Poly(minor.det(method="domain-ge"), *variables)
        assert f
        for gate in units:
            g = sp.Poly(gate, *variables)
            while f.rem(g).is_zero:
                f = f.exquo(g)
        assert f.total_degree() == 0
        return ii, jj, minor

    for i, ((x, y), p) in enumerate(zip(planes, mates)):
        mx, my = mu(x), mu(y)
        assert (mx*p).applyfunc(sp.factor).is_zero_matrix
        assert (mu(p)*x).applyfunc(sp.factor).is_zero_matrix
        ii, jj, minor = pivot(mx, 3)
        pivot(mu(p), 3)
        pivot(mx.row_join(my), 5)
        for z in planes[(i+1) % 3]:
            rhs = my*z
            vec = minor.inv()*rhs.extract(ii, [0])
            assert (mx[:, jj]*vec-rhs).applyfunc(sp.factor).is_zero_matrix
    print("PASS: three triangle colons for every admissible fourth binary form")


if __name__ == "__main__":
    main()
