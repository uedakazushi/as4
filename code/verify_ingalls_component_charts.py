"""Check six ordinary-isomorphism charts in prop:ingalls-component-comparison.

Run: python code/verify_ingalls_component_charts.py (requires SymPy).
Inputs: C. Ingalls, arXiv:2612.06596v1, Appendix B, relations (i)-(vi)
of F1, F2, F3, F4, F5, F10, and the six presentations in as4-moduli.tex.
All coefficient symbols are independent invertible torus coordinates over Q.
For F2 and F4/F5 we eliminate p3 using the indicated square-root cover.
Over an algebraically closed field these covers hit every torus point.

Each test constructs the two 6-by-16 coefficient matrices S,T in the
Appendix B word basis. It checks T = L*S and that a 6-by-6 minor of S,
det(L) and the generator-change determinant are Laurent units. Forward
tests run over the source torus (or its cover); reverse tests run over the
independent target parameters, using the explicit section of the chart.
"""

from itertools import combinations, product

import sympy as sp


X = sp.symbols("x1:5", commutative=False)
x1, x2, x3, x4 = X
words = [left * right for left, right in product(X, repeat=2)]
pairs = tuple(combinations(range(4), 2))
one = sp.S.One


def coefficients(expressions, basis):
    rows = []
    for expression in expressions:
        expanded = sp.expand(expression)
        row = [expanded.coeff(term) for term in basis]
        remainder = expanded - sum(value * term for value, term in zip(row, basis))
        assert sp.expand(remainder) == 0, f"Expression outside basis: {expanded}"
        rows.append(row)
    return sp.Matrix(rows)


def laurent_unit(value):
    coefficient, monomial = sp.factor(value).as_coeff_Mul()
    return coefficient.is_Rational and coefficient != 0 and all(
        symbol.is_Symbol and power.is_Integer
        for symbol, power in monomial.as_powers_dict().items() if symbol != 1
    )


def verify(label, source, target, generators):
    basis_change = coefficients(generators, X)
    assert laurent_unit(basis_change.det()), f"{label}: singular generator map"
    original = coefficients(source, words)
    transported = coefficients(target, words)
    assert original.shape == transported.shape == (6, 16)
    _, pivot_columns = original.rref()
    assert len(pivot_columns) == 6, f"{label}: source rank"
    source_minor = original[:, pivot_columns]
    assert laurent_unit(source_minor.det()), f"{label}: source minor"
    row_change = transported[:, pivot_columns] * source_minor.inv()
    assert laurent_unit(row_change.det()), f"{label}: singular row map"
    assert all(sp.cancel(c) == 0 for c in transported - row_change * original), label
    print(f"{label}: rank 6, T=L*S, det L = {sp.factor(row_change.det())}")


# The following functions use the order and signs of Appendix B.
def f1(s1, s2, s3, p1, p2, p3, p4):
    return [
        x1*x2 + s1*p4/p1*x2*x1, x1*x3 + s2*p2/p3*x3*x1,
        x1*x4 + s3*p1*p3/(p2*p4)*x4*x1, x2*x3 + p3/p1*x3*x2,
        x2*x4 + p4/p3*x4*x2, x3*x4 + p2/p1*x4*x3,
    ]


def f2(s1, s2, p1, p2, p3):
    return [
        x1**2 + s2**2*p1/p3*x4**2, x1*x2 + p2/(s2*p1)*x2*x1,
        x1*x3 - p1/p2*x3*x1, x2*x3 + s1*p2**2/p1**2*x3*x2,
        x2*x4 + s2*p1/p2*x4*x2, x3*x4 + p2/p1*x4*x3,
    ]


def f3(s1, s2, p1, p2, p3, p4):
    return [
        x1*x2 + s2**2*p4/(s1*p2)*x2*x1 + s2**2*p1/p2*x4**2,
        x1*x3 + p2/(s2**2*p3)*x3*x1, x1*x4 + p3/p4*x4*x1,
        x2*x3 + p3/p2*x3*x2, x2*x4 + p4/p3*x4*x2, x3*x4 + s2*x4*x3,
    ]


def f4_or_f5(sign12, sign14, s, p1, p2, p3):
    return [
        x1**2 + p2/(s**4*p3)*x3**2, x1*x2 + sign12*s**2*x2*x1,
        x1*x4 + sign14*s*x4*x1, x2*x3 + x3*x2/s**2 + s**2*p1/p2*x4**2,
        x2*x4 + x4*x2/s, x3*x4 + s*x4*x3,
    ]


def f10(s, p1, p2, p3, p4):
    return [
        x1*x2 + s**9*p4/p3*x2*x1 + s**2*p1/p3*x4**2, x1*x3 + s*x3*x1,
        x1*x4 + p2/(s**10*p4)*x3**2 + p3/(s**3*p4)*x4*x1,
        x2*x3 + x3*x2/s**3, x2*x4 + s**3*p4/p3*x4*x2, x3*x4 + s*x4*x3,
    ]


# The target functions take generators expressed in the source basis.
def quantum(q):
    return [X[i]*X[j] - coefficient*X[j]*X[i] for (i, j), coefficient in zip(pairs, q)]


def z0013(generators, a, b, c):
    u, v, y, t = generators
    return [u**2-v**2, y*u-a*u*y, y*v+a*v*y, t*u-b*u*t, t*v-b*v*t, t*y-c*y*t]


def y953(generators, ell, v, d, u):
    x, w, q, t = generators
    return [
        w*x-ell*x*w, q*x-u*x*q, q*w-v*w*q,
        t*x-x*t/ell, t*q-v/u**2*q*t, t*w-d*w*t-x**2,
    ]


def signed_component(generators, a, epsilon, delta):
    x, z, y, t = generators
    return [
        x**2-z**2, y*x-a*x*y, y*z-epsilon*a*z*y,
        t*x+a**2*x*t-y**2, t*z+delta*a**2*z*t, t*y-a*y*t,
    ]


def y1017(generators, A, B, h, k):
    a, b, c, d = generators
    return [
        b*a-A*a*b, c*a-B*a*c-h*b**2, d*a-A**6/B*a*d-k*c**2,
        c*b-A*b*c, d*b-A**3*b*d, d*c-B*c*d,
    ]


def main():
    s1, s2, s3, p1, p2, p3, p4 = sp.symbols("s1 s2 s3 p1 p2 p3 p4")
    a, b, c, ell, v, d, u = sp.symbols("a b c ell v d u")
    h, lam = sp.symbols("h lambda")

    source = f1(s1, s2, s3, p1, p2, p3, p4)
    q = (-s1*p4/p1, -s2*p2/p3, -s3*p1*p3/(p2*p4), -p3/p1, -p4/p3, -p2/p1)
    verify("F1 forward", source, quantum(q), X)
    m12, m13, m14, m23, m24, m34 = m = sp.symbols("m12 m13 m14 m23 m24 m34")
    source = f1(m12/(m23*m24), m13*m23/m34, m14*m34*m24, one, m34, m23, m23*m24)
    verify("F1 reverse", source, quantum([-coefficient for coefficient in m]), X)

    # h^2 = -s2^2*p1/p3, solved for p3 on the double cover.
    source = f2(s1, s2, p1, p2, -s2**2*p1/h**2)
    generators = (x1, h*x4, x3, x2)
    slope = p2/p1
    verify("F2 forward", source, z0013(generators, slope, -s2/slope, -s1*slope**2), generators)
    s2_section = -a*b
    source = f2(-c/a**2, s2_section, one, a, -s2_section**2)
    generators = (x1, x4, x3, x2)
    verify("F2 reverse", source, z0013(generators, a, b, c), generators)

    source = f3(s1, s2, p1, p2, p3, p4)
    square_coefficient = -s2**2*p1/p2
    generators = (x4, x2, x3, x1/square_coefficient)
    ore_coefficient = -s2**2*p4/(s1*p2)
    verify("F3 forward", source, y953(generators, -p4/p3, -p2/p3, ore_coefficient, -s2), generators)
    source = f3(-u**2*ell/(d*v), -u, v/u**2, -v, one, -ell)
    generators = (x4, x2, x3, x1)
    verify("F3 reverse", source, y953(generators, ell, v, d, u), generators)

    for name, signs_source, signs_target in [("F4", (-1, 1), (1, -1)), ("F5", (1, -1), (-1, 1))]:
        # lambda^2 = -s1^4*p3/p2, solved for p3 on the double cover.
        source = f4_or_f5(*signs_source, s1, p1, p2, -lam**2*p2/s1**4)
        generators = (x3, lam*x1, x4, -p2/(s1**2*p1)*x2)
        verify(name+" forward", source, signed_component(generators, -1/s1, *signs_target), generators)
        section = -1/a
        source = f4_or_f5(*signs_source, section, -section**(-2), one, -section**(-4))
        generators = (x3, x1, x4, x2)
        verify(name+" reverse", source, signed_component(generators, a, *signs_target), generators)

    generators = (x1, x3, x4, x2)
    source = f10(s1, p1, p2, p3, p4)
    target = y1017(generators, -1/s1, -s1**3*p4/p3, -p2/(s1**7*p3), -p1/(s1**7*p4))
    verify("F10 forward", source, target, generators)
    A, B, k = sp.symbols("A B k")
    section = -1/A
    p4_section = -B/section**3
    for label, tail_h, tail_k in [("reverse", h, k), ("reverse normalized", one, one)]:
        source = f10(section, -tail_k*section**7*p4_section, -tail_h*section**7, one, p4_section)
        verify("F10 "+label, source, y1017(generators, A, B, tail_h, tail_k), generators)


if __name__ == "__main__":
    main()
