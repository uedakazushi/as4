"""Confluent four-cycle with two double spectral points. Check all unit pivots."""
import sympy as sp


def main():
    b, v, w, z = sp.symbols("b v w z")
    h = 1+z
    times = (1, 1+v*z, b, b+w*z)
    gs = ((0, h, 2), (0, 1, 2), (2*h, 1, 0), (2, 1, 0))
    raw = [sp.kronecker_product(sp.Matrix([[t*t, t], [t, 1]]),
                                sp.Matrix([[a, c], [c, d]]))
           for t, (a, c, d) in zip(times, gs)]
    forms = []
    for i in (0, 2):
        assert (raw[i+1]-raw[i]).subs(z, 0).is_zero_matrix
        forms.extend((raw[i].subs(z, 0), (raw[i+1]-raw[i]).diff(z).subs(z, 0)))
    for j in (0, 2):
        f = sp.zeros(4)
        f[j, j+1], f[j+1, j] = 1, -1
        forms.append(f)

    def mu(x):
        return sp.Matrix.vstack(*(x.T * q for q in forms))

    def graph(t, l):
        a, c = ((1, 0), (0, 1), (1, -1))[l]
        return sp.Matrix([a, c, -t*a, -t*c])

    e, f, g, q = graph(1, 2), graph(b, 0), graph(b, 2), graph(1, 1)
    planes = ((e, q), (f, q), (g, q), (q, sp.Matrix([0, 0, 0, 1])))
    mates = (g, f, e, q)
    sample = {b: 3, v: 1, w: 2}

    def pivot(m, rank):
        m0 = m.subs(sample)
        rs, cs = m0.T.rref()[1], m0.rref()[1]
        assert len(rs) == len(cs) == rank
        m1 = m.extract(rs, cs)
        poly = sp.Poly(m1.det(method="domain-ge"), b, v, w)
        assert poly
        for gate in (b, b-1, v, w):
            d = sp.Poly(gate, b, v, w)
            while poly.rem(d).is_zero:
                poly = poly.exquo(d)
        assert poly.total_degree() == 0
        return rs, cs, m1

    for i, ((x, y), mate) in enumerate(zip(planes, mates)):
        mx, my = mu(x), mu(y)
        assert (mx*mate).applyfunc(sp.factor).is_zero_matrix
        assert (mu(mate)*x).applyfunc(sp.factor).is_zero_matrix
        rs, cs, minor = pivot(mx, 3)
        pivot(mu(mate), 3)
        pivot(mx.row_join(my), 5)
        pivot(my, 4 if i == 3 else 3)
        for pt in planes[(i+1) % 4]:
            w0 = my*pt
            vector = minor.inv()*w0.extract(rs, [0])
            assert (mx[:, cs]*vector-w0).applyfunc(sp.factor).is_zero_matrix
    print("PASS: two confluent double roots, four exact colons, all unit pivots")


if __name__ == "__main__":
    main()
