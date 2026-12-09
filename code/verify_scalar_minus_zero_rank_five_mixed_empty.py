"""Rank-six elimination and exact Hilbert obstructions in four mixed Jordan lifts."""
from itertools import combinations
import sympy as sp
from sympy.polys.agca.extensions import FiniteExtension

from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_zero_rank_five_mixed_xp import native_mixed, values, skew

a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u = values


def obstruction():
    X, Y, P, Q = coords = sp.symbols("X Y P Q")
    Z = sp.Matrix([[2*Q, 0, -2*Y, Q, P, -Y], [0, -Q, -P+2*X, 0, 0, X],
                   [Q, 0, Y, 0, -X, 0], [-P-2*X, Y, 0, -X, 0, 0]])
    from verify_scalar_minus_one_odd_remaining_rank_five import signs
    def odd(word):
        return sum((-1)**idx*signs.get(word[:idx]+((2 if ch == 0 else 3),)+word[idx+1:], 0)
                   for idx, ch in enumerate(word) if ch in (0, 3))
    assert Z == sp.Matrix([[sum(coords[z]*odd((z, left, middle, right)) for z in range(4))
                            for left, right in skew] for middle in range(4)])
    minors = [sp.Poly(Z.extract(rows, cols).det(), *coords)
              for rows in combinations(range(4), 2) for cols in combinations(range(6), 2)]
    quadratic = [x*y for pos, x in enumerate(coords) for y in coords[pos:]]
    assert sp.Matrix([[v.coeff_monomial(w) for w in quadratic] for v in minors]).rank() == 10


def cleared(M, col):
    return (M[1:, :]-M[1:, col]*M[0, :]/M[0, col]).applyfunc(sp.factor)


def eq(left, right):
    assert sp.cancel(left-right) == 0


def pure_square(eps):
    _, _, axis, M = native_mixed(sp.diag(0, 0, 1, eps))
    assert list(axis) == [0, o, n, r, q, s-eps*u]
    M = M.subs({n: 0, o: 0, q: 0, r: 0, s: eps*u})
    assert list(M[0, :]) == [f, k, 0, 0, t, u]
    case = M.subs({k: 0, h: -1/j, i: 0, g: 0, d: -1/j-j, u: 0, f: b*t/j})
    N = cleared(case, 4)
    eq(N[1, 1], b*j/2)
    eq(N[1, 3].subs(b, 0), (1-j**2)/2)
    case = M.subs({j: 0, f: 0, d: 0, m: 1/k, p: 0, l: -e*h/k})
    eq(case[2, 3], -e*i)
    eq(case[5, 2], h*(1-eps*k**2)/k)
    eq(case[5, 3], i*(1-eps*k**2)/k)
    eq(case[1, 2].subs({h: 0, i: 0}), 1)
    if eps:
        for sign in (1, -1):
            eq(case[5, 0].subs(k, sign), 2-e*i)
    H = j**2-eps*k**2
    case = M.subs({f: 0, d: b*j/k, m: (h*j+1)/k, p: i*j/k, t: j*u/k, g: k*i/j+k**2/u})
    N = cleared(case, 1)
    for col, variable, result in [(3, b, 2*k*(h*j+i*e)/j**2), (4, e, -2*u*H/(j*k)),
                                  (0, a, None), (2, l, None)]:
        solved = sp.solve(N[1, col], variable)[0]
        if result is not None:
            eq(solved, result)
        N = N.subs(variable, solved)
    eq(N[0, 3], 2*i**2*u*H/(j**2*k))
    eq(N[4, 3], i*(2*i*u*H+j*k*(H+1))/(j*k**2))
    N = N.subs(i, 0)
    eq(N[0, 2], 1-h**2)
    eq(N[0, 4], -(H+1))
    eq(N[2, 3], -(h*h*j+h*(H+1)+j)/k)


def yp_residual(eps):
    extra = sp.diag(0, 0, 0, eps)
    extra[1, 2] = extra[2, 1] = 1
    G, O, axis, M = native_mixed(extra)
    assert list(axis) == [o, 0, n, -t, q-eps*u, s]
    M = M.subs({o: 0, n: 0, t: 0, q: eps*u, s: 0})
    eq(M[2, 4], -e*j/2)
    eq(M[4, 4], -e*r/2-j**2)
    eq(M[1, 4].subs(j, 0), e*i/2+eps*f*u-1)
    case = M.subs({j: 0, k: 0, h: 0, r: 0, p: 0, l: 1/u, m: 2*eps*u, i: 2*(1-eps*f*u)/e})
    N = cleared(case, 5)
    eq(N[3, 3] if eps else N[1, 3], 3*u**2 if eps else -1)
    if not eps:
        return
    V, D, P = sp.symbols("V D P")
    N = cleared(M.subs({u: 1, f: 1, j: 0, e: 0, k: 0}), 5)
    N = N.subs({a: V+1, d: D+r, p: P+r**2})
    for col, variable, expected in [(0, c, V*r/2), (1, h, b*r/2), (2, l, 1+V*r**2/4), (3, m, r*D/2-1)]:
        eq(sp.solve(N[3, col], variable)[0], expected)
        N = N.subs(variable, expected)
    E = sp.Matrix([[2*D*(1-b)+V*i+(b*b-2*b)*r, -2*D*g+(b-2)*g*r+(b+2)*i, -D*i+2*P+(b-2)*i*r+2*g],
                   [V*(-D*r+b*r*r+2), -D*b*r+V*g*r*r+2*b-4, -D**2*r-2*D+V*i*r*r+(2*b-4)*r],
                   [D*b*r-P*V-2*b+4, D*g*r-P*b-2*g, -D*P+D*i*r-4*i]])
    for row, nr, factor in [(0, 0, 2), (1, 2, 4), (2, 4, 2)]:
        for col, nc in [(0, 0), (1, 1), (2, 3)]:
            eq(N[nr, nc]*factor, E[row, col])
        eq(N[nr, 2], N[nr, 0]*r/2)
    return G, O, extra


def parameters(V, B, R, G, D, P, I):
    return dict(zip(values, [V+1, B, V*R/2, D+R, 0, 1, G, B*R/2, I, 0, 0,
                             1+V*R**2/4, R*D/2-1, 0, 0, P+R**2, 1, R, 0, 0, 1]))


def check_growth(native):
    G, O, extra = native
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
    embeddings = sp.Matrix([[form[row//4, row%4] for form in forms] for row in range(16)])
    columns = embeddings*G.col_join(O.T)
    V, B, W = sp.symbols("V B W")
    R = sp.I
    general = parameters(V, B, R, (B**2+4/R**2)/V, B*R+2/R,
                         (B**2+4/R**2)*R**2/V, (B**2*R**2+4*B-4)/(V*R))
    B0, R0 = 1+W**2, 2*W/(1+W**2)
    special_g = i*W*B0*(W**2+3)/(2*(W**2-1))
    algebraic = FiniteExtension(sp.Poly(W**4+6*W**2+1, W, domain=sp.QQ.frac_field(i)))
    assert sp.Poly(W**4+6*W**2+1, W).is_irreducible

    def convert_algebraic(expr):
        num, den = sp.fraction(sp.cancel(expr))
        return algebraic(num)/algebraic(den)

    for subs, field, expected in [
        (general, GaussianField([V, B]), [1, 4, 10, 20, 35, 57]),
        (parameters(0, 2, r, g, 0, -g, 0), FractionField([g, r]), [1, 4, 10, 21]),
        (parameters(0, B0, R0, 0, (W**2-1)/W, 0, 0), FractionField([W]), [1, 4, 10, 20, 36]),
        (parameters(0, B0, R0, special_g, (W**2-1)/W, -4*special_g/B0**2, i),
         algebraic, [1, 4, 10, 20, 36]),
    ]:
        actual = columns.subs(subs, simultaneous=True)
        convert = convert_algebraic if field is algebraic else field.from_sympy
        data = [[(row//4, row%4, convert(sp.cancel(actual[row, col]))) for row in range(16)
                 if actual[row, col] != 0] for col in range(6)]
        assert hilbert(data, field, len(expected)-1)[0] == expected


if __name__ == "__main__":
    obstruction()
    for epsilon in (0, 1):
        pure_square(epsilon)
        native = yp_residual(epsilon)
    check_growth(native)
    print("PASS: odd contraction obstruction, four empty lifts and four characteristic-zero Hilbert bounds")
