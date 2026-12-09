"""The u=0 stratum of the two remaining quadratic mixed Jordan charts."""
from exact_multivariate_hilbert import FractionField, hilbert
from flint import fmpq
import sympy as sp

from verify_scalar_minus_zero_rank_five_mixed_empty import cleared, eq
from verify_scalar_minus_zero_rank_five_mixed_xp import native_mixed, skew, values
from verify_scalar_minus_two_even_secant_twisted_cubic_growth import advance

a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u = values


def columns(extra, G, O, coeffs):
    forms = []
    for v, w in [(0, 0), (0, 1), (0, 3), (1, 3), (2, 3)]:
        T = sp.zeros(4)
        T[v, w] = T[w, v] = 1
        forms.append(T)
    forms.append(extra)
    for v, w in skew:
        T = sp.zeros(4)
        T[v, w], T[w, v] = 1, -1
        forms.append(T)
    basis = sp.Matrix([[T[z//4, z%4] for T in forms] for z in range(16)])
    return basis*G.subs(coeffs, simultaneous=True).col_join(O.T)


def boundary_coefficients():
    return {u:0,n:0,o:0,q:0,r:0,s:0,a:-4*h*k/t,b:-k-2*i*k/t,c:-2*i,
            d:2*h,e:-t,f:0,g:h*k/t,j:0,l:h*t/k,m:(1+i*t)/k,p:-h*t/k}


def boundary(eps):
    extra = sp.diag(0, 1, 1, eps)
    G, O, axis, M = native_mixed(extra)
    assert list(axis) == [0, o, n, r, q, s-eps*u]
    base = {u: 0, n: 0, o: 0, q: 0, r: 0, s: 0}
    M = M.subs(base)
    assert list(M[0, :]) == [f, k, 0, 0, t, 0]
    eq(M[4, 5].subs(k, 0), f*t/2)

    # k=0, f=0, t nonzero. Read the left- and right-sided zero products.
    E = (j**2-1)/t
    one = dict(base)
    one.update({a: 0, b: 0, c: -2*E, d: -2*j, e: E, f: 0, g: 0, h: -j,
                i: -t, k: 0, l: E*p/t, m: j*p/t})
    assert cleared(M.subs(one), 4).is_zero_matrix
    C = columns(extra, G, O, one)
    first, second = C[:, 0]-E*C[:, 5]/t, C[:, 1]-j*C[:, 5]/t
    left = sp.zeros(16, 1)
    right = sp.zeros(16, 1)
    left[3], left[7] = -j-1, -t
    right[12], right[13] = 1-j, -t
    assert (second-left-right).applyfunc(sp.cancel).is_zero_matrix
    assert (first-2*(j-1)*left/t-2*(j+1)*right/t).applyfunc(sp.cancel).is_zero_matrix

    # f=0, k nonzero. These entries are forced to vanish before division by t.
    N = M.subs(f, 0)
    eq(N[4, 5], -j*k)
    N = N.subs(j, 0)
    eq(N[2, 5], -k*(e+t))
    N = N.subs(e, -t)
    eq(N[2, 3], i*t-k*m+1)
    eq(N[5, 5], -eps*k**2-i*t+k*m-t**2)
    eq(N[1, 4].subs(t, 0), -1)
    eq(N[1, 5], -d*k+g*t+h*k)
    eq(N[3, 5], -d*t+h*t+k*l)
    eq(N[2, 2], h*t-k*l)

    two = boundary_coefficients()
    ideal = sp.groebner([h**2+i**2-1, eps*k**2+t**2-1], h, i, k, t)
    for expr in cleared(M.subs(two, simultaneous=True), 1):
        assert ideal.reduce(sp.fraction(sp.cancel(expr))[0])[1] == 0
    eq(M[1, 2].subs(two, simultaneous=True), 1-h**2-i**2)
    if eps == 0:
        C = columns(extra, G, O, two).subs({h: 0, i: -1, k: 1, t: 1})
        rels = [{divmod(z, 4): fmpq(str(C[z, col])) for z in range(16) if C[z, col]}
                for col in range(6)]
        dims, coords = [1, 4], [{z: fmpq(1)} for z in range(4)]
        for degree in range(2, 7):
            dimension, coords = advance(dims[-1], dims[-2], coords, rels)
            dims.append(dimension)
        assert dims == [1, 4, 10, 20, 35, 56, 88]

    else:
        z = sp.Symbol("z")
        field = FractionField([z])
        K, T = 2*z/(1+z**2), (1-z**2)/(1+z**2)
        C = columns(extra, G, O, two).subs({k: K, t: T, h: K, i: -T},
                                          simultaneous=True).applyfunc(sp.cancel)
        rels = [[(v//4, v%4, field.from_sympy(C[v, col])) for v in range(16) if C[v, col]]
                for col in range(6)]
        assert hilbert(rels, field, 6)[0] == [1, 4, 10, 20, 35, 56, 87]

    # Permitted sign changes and rescalings give the exact tensor orbit formula.
    scale = sp.Symbol("scale", nonzero=True)
    for sigma in (-1, 1):
        for lam in ((-1, 1) if eps else (scale,)):
            lam = sp.sympify(lam)
            diag = sp.diag(1, sigma, lam, sigma*lam, lam, 1)
            gram = G.subs(two, simultaneous=True)
            target = gram.subs({k: k/lam, t: sigma*t, i: sigma*i}, simultaneous=True)
            assert (diag*gram*diag/(sigma*lam)-target).applyfunc(sp.cancel).is_zero_matrix


if __name__ == "__main__":
    for epsilon in (0, 1):
        boundary(epsilon)
    print("PASS: boundary elimination, two zero products, both conics and degree-six obstruction")
