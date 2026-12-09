"""All rank-six tensors with u*t nonzero in the mixed quadratic lifts."""
import sympy as sp

from exact_gaussian_hilbert import ImaginaryQuadraticField
from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_zero_rank_five_mixed_empty import cleared, eq
from verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary import columns
from verify_scalar_minus_zero_rank_five_mixed_xp import native_mixed, values

a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, P, q, r, s, t, u = values
J, R = sp.symbols("J R", nonzero=True)


def lifted(eps, free):
    coeffs = {n: 0, o: 0, q: 0, r: 0, s: eps*u, k: 0}
    coeffs.update(free)
    for var, expr in [(c, (a-f**2/u)*t/(2*u)-b*j/u-e+f*t/u),
                      (h, b*t/(2*u)-g*j/u-j),
                      (l, (c*t/2-h*j-1)/u), (m, (d*t/2-i*j)/u)]:
        coeffs[var] = sp.factor(expr.subs(coeffs, simultaneous=True))
    return coeffs


def residual(eps):
    G, O, _, M = native_mixed(sp.diag(0, 1, 1, eps))
    N = cleared(M.subs({k: 0, n: 0, o: 0, q: 0, r: 0, s: eps*u}), 5)
    four = lifted(eps, {})
    for col, var in enumerate([c, h, l, m]):
        eq(sp.diff(N[3, col], var), -u)
    N = N.subs(four, simultaneous=True)
    assert N[3, :4].applyfunc(sp.cancel).is_zero_matrix
    return G, O, N


def generic_j(eps, N):
    H = R**2-eps
    B = J**2-H
    F = -u*B/R**2
    E = -F*R
    b0 = 2*(E*g-F*i)/(J*u)
    d0 = 2*(E*i-F*P-1)/(J*u)
    a0 = F**2/u+2*(b0*E-d0*F)/(J*u)
    coeffs = {j: J*u, t: R*u, f: F, e: E, a: a0, b: b0, d: d0}
    Y = N.subs(coeffs, simultaneous=True).applyfunc(sp.factor)
    assert Y[1, :].is_zero_matrix and Y[3, :].is_zero_matrix
    W = (H**2+eps*J**2)*u**2-R**2
    L = J**2*R**2*u**2+B*P*u+R**2*H*g*u-R**2
    Q = B*P**2*u+R**2*H*(i**2-1)*u-2*R**2*P
    eq(R*Y[4, 4], W)
    eq(R**2*Y[0, 4], W-2*L)
    eq(-J*R**2*u*Y[4, 3], Q-(R*i+P)*W)
    # On H != 0 both divisions are by units on W=0, L=0.
    solve_g = sp.solve(L, g)[0]
    for entry in Y:
        num = sp.fraction(sp.cancel(entry.subs(g, solve_g)))[0]
        rem = sp.rem(num, Q, i)
        assert sp.rem(sp.fraction(sp.cancel(rem))[0], W, u) == 0
    return coeffs, Y


def zero_j(eps, N):
    zero = N.subs(j, 0)
    eq(zero[1, 0], d*f-b*e)
    eq(zero[1, 1], f*i-e*g)
    eq(zero[1, 3], f*P-e*i+1)
    f_zero = zero.subs({f: 0, b: 0, g: 0, i: 1/e, a: 0})
    eq(f_zero[0, 2], sp.Rational(1, 2))
    D = t*t-eps*u*u
    V, A = sp.symbols("V A")
    Y = zero.subs({e: V*f, d: V*b, i: V*g, P: V**2*g-1/f, a: A+f**2/u})
    eq(Y[0, 1], b*g*(t/u-V)/2)
    eq(Y[3, 4], (V*f*t-f*t**2/u)/2+D)
    eq(Y[0, 4].subs(V, t/u), (f-g)*D/u-1)
    Y = Y.subs(V, t/u-2*D/(f*t))
    X, Yg, Z = f*D/u, g*D/u, D**2/t**2
    eq(Y[0, 4], X-2*Yg-1+2*Yg*Z/X)
    eq(Y[4, 4]*f*t/D-Y[0, 4], 2*Yg*(X-Z)**2/(X*Z))
    F = u/D
    Bcut = Y.subs({g: 0, f: F})
    eq(Bcut[0, 0]*2*t*u, (4*D**2-t**2)*b**2+4*u**2)
    eq(Bcut[2, 1]*4*u**2, (2*D**2-t**2)*b**2-4*u**2)
    eq(Bcut[2, 0], b*D*(A*D-4*u)/(2*u**2))
    for active, a0, remove, relation in [
        (g, 4*F*(F-g)/g, {b: 0}, D**2-t**2),
        (b, 4*F, {g: 0, b: 2*sp.I*F}, 3*D**2-t**2),
    ]:
        if active == g:
            eq(Y[0, 0].subs({b: 0, f: F, A: 4*F*(F-g)/g}),
               -2*(D**2-t**2)*(F-g)/(t*D))
        for entry in Y:
            num = sp.fraction(sp.cancel(entry.subs({**remove, A: a0, f: F}, simultaneous=True)))[0]
            # On eps=0 the equation has a t^2 factor, and t is a unit.
            divisor = relation/t**2 if eps == 0 else relation
            assert sp.rem(num, sp.cancel(divisor), t) == 0


def dimensions(C, field, degree):
    data = [[(v//4, v%4, field.from_sympy(C[v, col])) for v in range(16) if C[v, col]]
            for col in range(6)]
    return hilbert(data, field, degree)[0]


def exceptional_h(eps, G, O, coeffs, Y):
    if not eps:
        return
    extra = sp.diag(0, 1, 1, 1)
    for sign in (1, -1):
        cut = {J: sign/u, R: 1, P: 0}
        sol = -(i**2+1)/(2*u)
        eq(Y[0, 1].subs(cut, simultaneous=True).subs(g, sol), 0)
        assert sp.factor(sp.diff(Y[0, 1].subs(cut, simultaneous=True), g)) != 0
        assert Y.subs(cut, simultaneous=True).subs(g, sol).applyfunc(sp.cancel).is_zero_matrix
        C = columns(extra, G, O, lifted(1, {**coeffs, P: P})).subs(cut, simultaneous=True).subs(g, sol)
        assert dimensions(C, FractionField([u, i]), 4) == [1, 4, 10, 20, 37]


def exceptional_j(eps, G, O):
    z = sp.Symbol("z")
    uv = 2*z/(1-z**2) if eps else 1
    tv = (1+z**2)/(1-z**2) if eps else 1
    for sign in (1, -1):
        free = {j: sign, f: 0, e: 0, a: 0, b: 0, d: -2*sign, g: 0,
                P: (i**2-1)/(2*u)}
        C = columns(sp.diag(0, 1, 1, eps), G, O, lifted(eps, free)).subs({t: tv, u: uv})
        assert dimensions(C, FractionField([i, z]), 4) == [1, 4, 10, 20, 37]


def exceptional_g(eps, G, O):
    z = sp.Symbol("z")
    uv = z/(z**2-eps)
    tv = z*uv
    F = 1/z
    for sign in ((1, -1) if eps else (0,)):
        gv = 1/(z+sign)
        coeffs = {a: 4*F*(F-gv)/gv+F**2/uv, b: 0, j: 0, f: F, e: -z*F, d: 0,
                  P: z**2*gv-1/F, i: -z*gv, g: gv, u: uv, t: tv}
        A = lifted(eps, coeffs)
        A[s] = eps*uv
        C = columns(sp.diag(0, 1, 1, eps), G, O, A)
        if not eps:
            C = C.subs(z, 1)
        assert dimensions(C, FractionField([z]), 5) == [1, 4, 10, 20, 35, 59]


def exceptional_b(eps, G, O):
    # D/t=1/sqrt(3), parametrize by R=t/u. For eps=0 one may scale to R=1.
    z = sp.Symbol("z", real=True, nonzero=True)
    uv = z/(sp.sqrt(3)*(z*z-eps))
    tv = z*uv
    F = uv/(tv**2-eps*uv**2)
    V = z/3
    b0 = 2*sp.I*F
    coeffs = {a: 4*F+F**2/uv, b: b0, j: 0, f: F, e: V*F, d: V*b0,
              P: -1/F, i: 0, g: 0, u: uv, t: tv}
    A = lifted(eps, coeffs)
    # s=eps*u and the four triangular coefficients require the same specialization.
    A[s] = eps*uv
    C = columns(sp.diag(0, 1, 1, eps), G, O, A)
    D = sp.diag(1, sp.sqrt(3), 1, sp.I*sp.sqrt(3))
    C = sp.Matrix(sp.kronecker_product(D, D)*C)
    for col in range(6):
        pivot = next(z0 for z0 in reversed(C[:, col]) if z0 != 0)
        C[:, col] = C[:, col].applyfunc(lambda x: sp.expand_complex(sp.cancel(x/pivot)).expand())
    if not eps:
        C = C.subs(z, 1)
    assert dimensions(C, ImaginaryQuadraticField([z], -3), 6) == [1, 4, 10, 20, 35, 56, 86]


if __name__ == "__main__":
    for epsilon in (0, 1):
        gram, odd, residual_rows = residual(epsilon)
        coeff, matrix = generic_j(epsilon, residual_rows)
        zero_j(epsilon, residual_rows)
        exceptional_h(epsilon, gram, odd, coeff, matrix)
        exceptional_j(epsilon, gram, odd)
        exceptional_g(epsilon, gram, odd)
        exceptional_b(epsilon, gram, odd)
    print("PASS: both open charts, all rank-six branches and their fourth/sixth-degree exclusions")
