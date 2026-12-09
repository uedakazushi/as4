"""Rational smooth point of the CY fully supported decomposable (FDC3) family."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from moduli_tangent import build_tangent_data
from verify_cy_one_commutator_double_split_cross_triple_reduction import R, x, g


def coefficients(p, m, z, v):
    # (FD2), (FD3), (FRE1)--(FRE4) give a chart covering all ordinary classes.
    s, t = (p+m)/2, (p-m)/2
    h, k = sp.Rational(1, 64)-p**2/4, sp.Rational(1, 64)-m**2/4
    e, f = v+k**2/s, v-k**2/t
    d = k*p*z-m*v-2*k**2
    j = m*h*z-p*v+k*m*t-2*k**2
    n = h*k*d/t+f*j
    x2, x4 = (z*z+v/s)/e, -h*h/t+2*h*k*j/(t*d)+f*j**2/d**2
    x7 = -n/d
    ratio = m/(k*p)
    x5 = ratio*(x7-h*z)+v/k
    x1 = ratio*(x5-h*x2-s)+z/k
    x3 = ratio*(x4-h*x5-h*t)+x7/k
    x0 = ratio*(x3-h*x1)+(x5-m)/k
    factors = [s, t, h, k, p, e, d, s*z-k, 32*(p*v-m*h*z)+k*(1-16*p*m)]
    for sign in [1, -1]:
        b = 4*m+sign
        u = (4*p-sign)*b*z+64*v
        factors.append(s*u**2+128*k**2*u-16*t*b**2*(sign*v+4*k**2))
    return [x0, x1, x2, x3, x4, x5, z, x7, v, s, 1, 1, h, k, t], factors


def main():
    point = list(map(sp.Integer, [2, 1, 2, 3]))
    values, factors = coefficients(*point)
    assert all(factors)
    outputs = {**dict(zip(x, values)), g: sp.Rational(1, 8)}
    relation = R.subs(outputs)
    derivatives = []
    t = sp.Symbol("t")
    jacobian = R.reshape(96, 1).jacobian(x).subs(outputs)
    for index in range(4):
        arc = point.copy()
        arc[index] += t
        value, _ = coefficients(*arc)
        velocity = sp.Matrix(value).diff(t).subs(t, 0)
        derivatives.append((jacobian*velocity).reshape(16, 6))
    data = build_tangent_data(relation, derivatives)
    saturated = data["orbit"].row_join(data["parameters"])
    ranks = tuple(DomainMatrix.from_Matrix(matrix).rank() for matrix in
                  [data["mu"], data["theta"], data["orbit"], data["parameters"], saturated])
    assert ranks == (44, 41, 15, 4, 19)
    assert data["theta"]*saturated == sp.zeros(80, 20)
    print("PASS: (FDC3) regularity factors and exact QQ ranks", ranks)


def shared_boundary():
    from verify_moduli_cy_shared_square import relations
    tau = sp.Symbol("tau")
    central = relations(0, sp.Rational(1, 4), -sp.Rational(1, 4), 2, 0)
    arc = central.copy()
    # Changes to SRQ1 relations 1, 2 and 5, in column convention.
    for row, col, coefficient in [(3, 0, -4), (12, 0, -4), (11, 1, 12),
                                  (13, 1, -16), (14, 1, -12), (3, 4, -1), (12, 4, 1)]:
        arc[row, col] += coefficient*tau
    arc[3, 1] -= 4*tau**2
    arc[12, 1] += 4*tau**2
    assert arc.subs(tau, 0) == central
    data = build_tangent_data(central)
    assert DomainMatrix.from_Matrix(data["theta"]).rank() == 41

    field = sp.QQ_I.frac_field(tau)
    u = field.gens[0]
    i = field.from_sympy(sp.I)
    p = i/(32*u**2)
    z = (8*u**2+3*i)/(16*(8*u**2+i))
    v = (u**2-3*i/4)*(u**2+3*i/8)**2/(1024*u**6)
    values, factors = coefficients(p, 3*p, z, v)
    assert all(factors)
    values = [field.to_sympy(field.convert(value)) for value in values]
    target = R.subs({**dict(zip(x, values)), g: sp.Rational(1, 8)})
    d1 = -(8*tau**2+3*sp.I)/(64*tau**2)
    d2 = -(8*tau**2+sp.I)/(64*tau**2)
    basis = sp.Matrix([[1, 1, 1, 1], [8*sp.I*tau, -8*sp.I*tau, 0, 0],
                       [0, 0, 8*sp.I*tau, -8*sp.I*tau], [0, 0, -8*tau, -8*tau]])
    change = sp.diag(1, d1*d2, d2, d1)*basis.inv()
    def exact(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)
    transformed = exact(sp.kronecker_product(change, change))*exact(arc)
    target = exact(target)
    assert transformed.rank() == target.rank() == transformed.hstack(target).rank() == 6
    print("PASS: the shared 18-dimensional locus specializes from FDC3, with tangent dimension 19.")


def two_square_boundary():
    from verify_cy_one_commutator_double_split_external_both import F
    from verify_cy_one_commutator_two_squares_cross_open import (
        R as target_basis, F as target_top, surface, finite_chart, aa, v as chart_v)
    tau = sp.Symbol("tau")
    field = sp.QQ.frac_field(tau)
    u = field.gens[0]
    values, factors = coefficients(-4*u, field.zero,
                                   -(4096*u**4+1024*u**3-1)/(1024*u**2),
                                   (4096*u**4+1)/(65536*u**2))
    assert all(factors)
    values = [field.to_sympy(field.convert(value)) for value in values]
    matrix = F.subs({**dict(zip(x, values)), g: sp.Rational(1, 8)})
    basis = sp.Matrix([[1, 1, 0, 0], [tau, -tau, 0, 0],
                       [0, 0, 1, 1], [0, 0, tau, -tau]])*sp.diag(1, -64, -8, 8)
    def exact(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)
    change = exact(sp.kronecker_product(basis, basis))
    transformed = (change*exact(matrix)*change.transpose())*(1/(16384*u**2))
    central = transformed.to_Matrix().subs(tau, 0)
    def specialize(matrix):
        return (matrix.subs(surface()).subs(finite_chart(), simultaneous=True)
                .subs({aa: 16, chart_v: sp.Rational(1, 8)}))
    assert central == specialize(target_top)
    relation = specialize(target_basis)
    assert central.rank() == relation.row_join(central).rank() == relation.rank() == 6
    assert DomainMatrix.from_Matrix(build_tangent_data(relation)["theta"]).rank() == 41
    e = sp.Symbol("e")
    a = 2*tau-tau**3/32+e*tau**4
    infinity = [a, a/tau, 2/tau-a/tau**2, 2/tau**2-a/tau**3, 1/(32*tau)-2/tau**3+a/tau**4]
    assert [sp.cancel(coefficient).subs(tau, 0) for coefficient in infinity] == [0, 2, 0, sp.Rational(1, 32), e]
    print("PASS: both two-square crossed charts specialize from FDC3; endpoint tangent dimension 19.")


if __name__ == "__main__":
    main()
    shared_boundary()
    two_square_boundary()
