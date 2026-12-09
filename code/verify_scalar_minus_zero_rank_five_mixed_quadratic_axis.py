"""The u != 0, t = 0 coefficient schemes and their exceptional Hilbert strata."""
import sympy as sp

from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_zero_rank_five_mixed_empty import cleared, eq
from verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary import columns
from verify_scalar_minus_zero_rank_five_mixed_xp import native_mixed, values

a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u = values


def axis_coefficients():
    F = -(u**2+1)/u
    H = sp.I*(F*p+1)/u
    coeffs = {k:0,t:0,n:0,o:0,q:0,r:0,s:u}
    coeffs.update({a: F**2/u-4*F*(F*p+1)/u**2, b: 2*sp.I*F*i/u, c: 2*F*i/u,
                   d: 2*H, e: 0, f: F, g: F*(1-p/u), h: H, j: sp.I*u,
                   l: F*p/u, m: -sp.I*i})
    return coeffs


def axis(epsilon):
    extra = sp.diag(0, 1, 1, epsilon)
    G, O, kernel, M = native_mixed(extra)
    assert list(kernel) == [0, o, n, r, q, s-epsilon*u]
    base = {k: 0, t: 0, n: 0, o: 0, q: 0, r: 0, s: epsilon*u}
    N = cleared(M.subs(base), 5)
    eq(N[3, 4], -j**2-epsilon*u**2)
    if not epsilon:
        N = N.subs({j: 0, c: -e, h: 0, l: -1/u, m: 0})
        eq(N[0, 2], 1-e*i/2)
        eq(N[2, 3], e*p-i/u)
        eq(N[4, 2], e*p/2)
        return
    N = N.subs(j, sp.I*u)
    eq(N[1, 4], -sp.I*u*e/2)
    N = N.subs(e, 0)
    for row, col, variable in [(3, 0, c), (3, 1, h), (3, 2, l), (3, 3, m),
                               (1, 0, a), (1, 1, b), (1, 3, d)]:
        assert sp.factor(sp.diff(N[row, col], variable)).as_numer_denom()[0].subs(u, 1) != 0
        N = N.subs(variable, sp.solve(N[row, col], variable)[0])
    eq(N[0, 4], 2*f*p-f*u+2*g*u+u**2+1)
    eq(N[2, 4], -sp.I*(2*f*p+f*u+2*g*u+3*u**2+3))
    F = -(u**2+1)/u
    N = N.subs(g, f*(1-p/u)).subs(f, F)
    conic = i**2-p**2-(p/u-1)**2
    eq(N[4, 3], -sp.I*conic)
    for entry in N:
        assert sp.rem(sp.fraction(sp.cancel(entry))[0], conic, i) == 0

    coeffs = axis_coefficients()
    gram = G.subs(coeffs, simultaneous=True)
    for entry in cleared(M.subs(coeffs, simultaneous=True), 5):
        assert sp.rem(sp.fraction(sp.cancel(entry))[0], conic, i) == 0
    det = gram.det(method="domain-ge")
    assert sp.rem(sp.fraction(sp.cancel(det+4))[0], conic, i) == 0
    signs = sp.diag(1, -1, -1, 1, -1, 1)
    assert (signs*gram*signs-gram.subs(i, -i)).applyfunc(sp.cancel).is_zero_matrix

    C = columns(extra, G, O, coeffs)
    z = sp.Symbol("z")
    field = GaussianField([z])
    tests = [({u: v, i: z, p: v*(1-z**2)/2}, [1, 4, 10, 20, 37]) for v in (sp.I, -sp.I)]
    tests.append(({u: z, p: z, i: z}, [1, 4, 10, 20, 35, 63]))
    for substitution, expected in tests:
        matrix = C.subs(substitution, simultaneous=True).applyfunc(sp.cancel)
        rels = [[(v//4, v%4, field.from_sympy(matrix[v, col])) for v in range(16) if matrix[v, col]]
                for col in range(6)]
        assert hilbert(rels, field, len(expected)-1)[0] == expected


if __name__ == "__main__":
    for epsilon in (0, 1):
        axis(epsilon)
    print("PASS: full t=0 rank locus, normalized stabilizers and three characteristic-zero strata")
