"""Exact boundary shear and ordinary tangent ranks of the mixed rank-five quadratic lifts."""
from itertools import combinations_with_replacement

import sympy as sp

from moduli_tangent import build_tangent_data
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    A, B, C, J, Jp, K, R, eta, exception, k as ratio_k, q as ratio_q, time_squared,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_elliptic_flags import (
    circle, data as flag_data,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_rational_base import (
    coefficients, field, native_table,
)
from verify_scalar_minus_zero_rank_five_mixed_quadratic_open import (
    P, a, b, c, d, e, f, g, h, i, j, k, l, lifted, m, n, o, q, r, s, t, u, values,
)
from verify_scalar_minus_zero_rank_five_mixed_quadratic_open_two_squares import (
    native_columns, v, w, z,
)


def verify_boundary():
    tau, T, K, imag, parameter = sp.symbols("tau T K imag parameter")
    conic = K**2 + T**2 - 1

    def reduce_conic(expr):
        numerator, denominator = sp.cancel(expr).as_numer_denom()
        if denominator.has(K):
            conjugate = denominator.subs(K, -K)
            numerator *= conjugate
            denominator *= conjugate
        return sp.factor(sp.rem(numerator.expand(), conic, K)
                         / sp.rem(denominator.expand(), conic, K))

    def specialize(expr):
        expr = reduce_conic(expr)
        den = expr.as_numer_denom()[1].subs(tau, 0)
        # K*T != 0 on the full boundary.  No division by imag or parameter.
        assert den != 0
        assert all(factor in (T, T-1, T+1) for factor, _ in sp.factor_list(den)[1])
        return sp.factor(expr.subs(tau, 0))

    cross = T/(1-tau**2)
    self_pair = tau*cross
    ratio = 1/tau
    mixed = -K/tau
    shift = (ratio**2-1)*self_pair
    assert reduce_conic(shift**2 + mixed**2 - ratio**2) == 0
    F = reduce_conic(shift - 1/self_pair)
    assert reduce_conic(F + self_pair*((mixed/self_pair)**2-ratio**2+1)/ratio**2) == 0
    E = -ratio*F
    G = reduce_conic((1-mixed**2+F*parameter)/shift)
    B = reduce_conic(2*(E*G-F*imag)/mixed)
    D = reduce_conic(2*(E*imag-F*parameter-1)/mixed)
    A = reduce_conic(F**2/self_pair + 2*(B*E-D*F)/mixed)
    coeff = lifted(1, {a:A, b:B, d:D, e:E, f:F, g:G, i:imag, j:mixed,
                       P:parameter, t:cross, u:self_pair})
    coeff[s] = self_pair
    gram = sp.zeros(6)
    for (row, col), name in zip(combinations_with_replacement(range(6), 2), values):
        gram[row, col] = gram[col, row] = coeff[name]

    shear = sp.eye(6)
    change = K/self_pair
    shear[0, 1], shear[0, 5], shear[1, 5], shear[2, 3] = 2*change, change**2, change, change
    special = (shear*gram*shear.T).applyfunc(specialize)
    height = -parameter*K/T
    expected = {
        a:-4*height*K/T, b:-K-2*imag*K/T, c:-2*imag, d:2*height, e:-T, f:0,
        g:height*K/T, h:height, i:imag, j:0, k:K, l:height*T/K, m:(1+imag*T)/K,
        n:0, o:0, P:parameter, q:0, r:0, s:0, t:T, u:0,
    }
    for (row, col), name in zip(combinations_with_replacement(range(6), 2), values):
        assert reduce_conic(special[row, col]-expected[name]) == 0, name
    assert reduce_conic(specialize(1+(2*parameter+F*parameter**2)/shift) - (1-height**2)) == 0


def verify_tangent():
    columns = native_columns()
    point = {z:2, v:3, w:5}
    derivatives = [columns.diff(var).subs(point) for var in (z, v, w)]
    data = build_tangent_data(columns.subs(point), derivatives)
    orbit, parameters = data["orbit"], data["parameters"]
    saturated = orbit.row_join(parameters)
    assert (data["theta"]*saturated).is_zero_matrix
    matrices = (data["mu"], data["theta"], orbit, parameters, saturated)
    ranks = tuple(matrix.to_DM().rank() for matrix in matrices)
    assert ranks == (44, 41, 15, 3, 18), ranks
    print("QQ at (z,v,w)=(2,3,5):", ranks)


def verify_three_eigenvalues():
    R, V, H, U = map(sp.Integer, (2, 4, 3, 5))
    angle, _ = circle(H)
    first = (H+1)*U + (H-1)*(R**2+1-2*R*angle)
    second = (H-1)*U + (H+1)*(R**2+1+2*R*angle)
    *_, A, B, C = flag_data(R, V, H)
    psi = A*U**2+B*U+C
    assert (first, second, psi) == (sp.Rational(126,5), sp.Rational(198,5),
                                    sp.Rational(3494324196,15625))
    point = map(field, (R, V, H, U))
    rows = native_table(coefficients(*point, domain=field), field)
    columns = sp.Matrix([[field.to_sympy(value) for value in row] for row in rows])
    tangent = build_tangent_data(columns)
    ranks = tuple(tangent[name].to_DM().rank() for name in ("mu", "theta", "orbit"))
    assert ranks == (44, 41, 15), ranks
    print("QQ at (R,V,H,U)=(2,4,3,5):", ranks)


def verify_balanced_limits():
    # F/J on the formerly exceptional projection.  Differentiate at fixed p,s.
    k, q = ratio_k, ratio_q
    h = k-1
    H = (R-1)**2/(4*time_squared)
    z, free_s = sp.symbols("z free_s")

    def at_pole(expr):
        return sp.factor(expr.subs(q, exception))

    aa, bb, cc, HH = map(at_pole, (A, B, C, H))
    slope = sp.diff(J, q)
    da, db, dh = (at_pole(sp.diff(expr, q)) for expr in (A, B, H))
    n_base = (cc*free_s/aa+h*(R**2-1)/(4*K))/R
    val0 = aa*(n_base**2+HH)-2*bb*free_s**2+8*K*(R**2+1)*HH*free_s/(R**2-1)
    assert sp.factor(val0) == 0
    p0 = (R**2*k**2-1)/((R**2-1)*K)+(z-R**2*h**2/(4*z))/2
    s0 = k*(R**2*h+2)/(2*K)-k*z/K-at_pole(eta)/2
    n0 = sp.factor(n_base.subs(free_s, s0))
    assert sp.factor(n0-z/(R*K)) == 0
    dn = slope*(p0-1/K)/(R*aa)-cc*s0*da/(R*aa**2)
    first = da*(n0**2+HH)+aa*(2*n0*dn+dh)-2*db*s0**2+8*K*(R**2+1)*dh*s0/(R**2-1)
    assert sp.factor(first) == 0

    # R=-1: a point in the coefficient base where all graph denominators are units.
    sample = {R:-1, k:-sp.Rational(3,2), q:-1}
    assert [expr.subs(sample) for expr in (A,B,J,Jp,time_squared)] == [
        -8, -sp.Rational(3,2), -sp.Rational(1,2), 2, 4]

    # Double resonance: choose the slope delta=(R^2+1)/B before specializing.
    delta, n0, s0, eps = sp.symbols("delta n0 s0 eps")
    sub = {R**2:delta*eps-1, q:(eps+2)/K}
    for expr, expected in ((A,-2*k-delta*h**2), (J,-2*k+delta*h), (Jp,-2-delta*h)):
        assert sp.factor(sp.cancel(expr.subs(sub, simultaneous=True)/eps).subs(eps, 0)-expected) == 0
    H0 = h**2/(4*K**2)
    residual = (-2*k-delta*h**2)*(n0**2+H0)-2*s0**2-4*K*delta*H0*s0
    derivative = sp.diff(residual, delta)
    assert derivative != 0
    slope = sp.factor(-residual.subs(delta,0)/derivative)
    assert sp.diff(slope, s0) != 0


if __name__ == "__main__":
    verify_boundary()
    verify_tangent()
    verify_three_eigenvalues()
    verify_balanced_limits()
