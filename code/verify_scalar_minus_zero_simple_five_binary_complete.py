"""Exclude all ten dense five-edge supports using a plane curve and its exceptional fibres."""
from functools import lru_cache
from itertools import combinations_with_replacement

import sympy as sp
from flint import fmpq, fmpq_mpoly, fmpq_poly, nmod_mat, nmod_poly
from verify_scalar_minus_zero_simple_four_binary_projection import (
    OPEN_POLY, RING, component, encode, projection, singular, w, z,
)
from verify_scalar_minus_zero_simple_one_binary import EDGES, Q, T, U, W, Z, arrow, native_blocks


@lru_cache(None)
def polynomial(value):
    return fmpq_mpoly(encode(value), RING)


def off_boundary(value):
    while not (d := value.gcd(OPEN_POLY)).is_constant():
        value = value/d
    return value/value.leading_coefficient()


def middle_kernel():
    roots = (0, 1, Z, W)
    _, gram, mixed, curve = native_blocks(roots)
    native = gram*mixed.inv().T*curve-mixed
    matching = {U[5]: 0, arrow((2, 0)): 1, arrow((2, 1)): 1, arrow((3, 1)): 1}
    rho = Z*(W-1)*(Z-W-1)/(W*(Z-1)*(Z-W+1))
    assert sp.cancel(native[35].xreplace(matching).subs(arrow((3, 0)), rho)) == 0
    assert off_boundary(polynomial(sp.fraction(rho)[0])) == 1
    assert off_boundary(polynomial(sp.fraction(rho)[1])) == 1
    matching[arrow((3, 0))] = rho
    core = gram.xreplace(matching)*mixed.inv().T*curve.xreplace(matching)-mixed
    middle = [*U[1:5], *(arrow(e) for e in ((0, 1), (1, 0), (2, 3), (3, 2))), *Q]
    low = (11, 17, 23, 29, 31, 32, 33, 34)
    rows = []
    for i in low:
        expr = sp.Poly(core[i], *middle)
        assert all(sum(powers) == 1 for powers, _ in expr.terms())
        cs = [sp.factor(expr.coeff_monomial(v)) for v in middle]
        den = sp.lcm_list([sp.denom(c) for c in cs])
        assert off_boundary(polynomial(den)) == 1
        rows.append([sp.cancel(c*den).expand() for c in cs])
    A = sp.Matrix(rows).to_DM()
    reduced, denominator, pivots = A.rref_den(method='FF')
    assert pivots == (0, 1, 2, 3, 4, 5, 6, 8)
    # Primitive columns still span at every point where their free entries are nonzero.
    free = [i for i in range(len(middle)) if i not in pivots]
    den = polynomial(A.domain.to_sympy(denominator))
    reduced = reduced.to_Matrix()
    columns = []
    exceptional = []
    for j in free:
        col = [RING.constant(0)]*len(middle)
        col[j] = den
        for i, pivot in enumerate(pivots):
            col[pivot] = -polynomial(reduced[i, j])
        common = den
        for v in col:
            common = common.gcd(v)
        col = [v/common for v in col]
        columns.append(col)
        exceptional.append(col[j])
    # RREF can discard a common factor of the pivot minor. Retain the actual minor.
    actual_minor = A.extract(list(range(8)), list(pivots)).det()
    exceptional.append(polynomial(A.domain.to_sympy(actual_minor)))
    return core, middle, columns, exceptional


def middle_quadrics():
    core, middle, columns, exceptional = middle_kernel()
    outgoing = [arrow(e) for e in ((0, 2), (0, 3), (1, 2), (1, 3))]
    rows = []
    zero = RING.constant(0)
    for j, e in enumerate(EDGES):
        for k, g in enumerate(EDGES):
            if sum(v < 2 for v in e+g) != 2:
                continue
            coeffs = {ex: sp.factor(c) for ex, c in sp.Poly(core[6*j+k], *(middle+outgoing)).terms()}
            den = sp.lcm_list([sp.denom(c) for c in coeffs.values()])
            assert off_boundary(polynomial(den)) == 1
            row = [zero]*11
            for powers, coefficient in coeffs.items():
                c = polynomial(sp.cancel(coefficient*den))
                indices = [i for i, n in enumerate(powers) for _ in range(n)]
                if not indices:
                    row[10] += c
                elif len(indices) == 1:
                    index, = indices
                    assert 11 <= index < 15
                    row[6+index-11] += c
                else:
                    a, b = indices
                    assert a < 11 and b < 11
                    for pos, (s, t) in enumerate(combinations_with_replacement(range(3), 2)):
                        row[pos] += c*(columns[s][a]*columns[t][b]+
                                       (columns[t][a]*columns[s][b] if s != t else 0))
            rows.append(row)
    assert len(rows) == 18

    def primitive(row):
        d = next(v for v in row if v)
        for v in row:
            d = d.gcd(v)
        exceptional.append(d)
        return [v/d for v in row]

    pivots = ((6, 6), (7, 1), (8, 16), (9, 11))
    for col, index in pivots:
        pivot = rows[index]
        c = pivot[col]
        exceptional.append(c)
        for i, row in enumerate(rows):
            if i != index and row[col]:
                a = row[col]
                g = c.gcd(a)
                rows[i] = primitive([(c/g)*x-(a/g)*y for x, y in zip(row, pivot)])
    rows = [primitive(r[:6]+[r[10]]) for i, r in enumerate(rows) if i not in {j for _, j in pivots}]
    keep = (1, 2, 4, 9, 12)
    assert all(not rows[i][6] for i in keep)
    return [rows[i][:6] for i in keep], exceptional


def cofactors(matrix):
    @lru_cache(None)
    def det(columns):
        if not columns:
            return RING.constant(1)
        row = len(columns)-1
        return sum(((-1)**(row+i)*matrix[row][j]*det(columns[:i]+columns[i+1:])
                    for i, j in enumerate(columns)), RING.constant(0))
    return [(-1)**j*det(tuple(i for i in range(6) if i != j)) for j in range(6)]


X = fmpq_poly([0, 1])


def squarefree(p):
    return p/p.gcd(p.derivative())


def coordinate_conditions():
    f = projection(30)
    rows, exceptions = middle_quadrics()
    ms = cofactors(rows)
    d = next(v for v in ms if v)
    for v in ms:
        d = d.gcd(v)
    exceptions.append(d)
    v = [c/d for c in ms]
    minors = (v[3]*v[5]-v[4]**2, v[1]*v[5]-v[2]*v[4])
    cache = {}

    def resultant(g):
        key = str(g)
        if key not in cache:
            coeff = {j: c for (i, j), c in f.resultant(g, 0).terms() if i == 0}
            cache[key] = squarefree(fmpq_poly([coeff.get(j, 0) for j in range(max(coeff)+1)]))
        return cache[key]

    def projected(h):
        return squarefree(product(resultant(g) for g, _ in off_boundary(h).factor()[1]))

    constraints = [projected(m) for m in minors]
    bound = constraints[0].gcd(constraints[1])
    assert (constraints[0].degree(), bound.degree()) == (167, 115)
    exceptional = {str(g) for p in exceptions for g, _ in off_boundary(p).factor()[1]}
    assert sorted(fmpq_mpoly(g, RING).total_degree() for g in exceptional) == [2, 4]
    for g in exceptional:
        bound *= resultant(fmpq_mpoly(g, RING))
    bound = squarefree(bound)
    bound = bound.gcd(bound(1-X))
    assert bound.degree() == 45
    return f, bound


def product(values):
    result = fmpq_poly([1])
    for value in values:
        result *= value
    return result


def residue(value, prime):
    return int(value.numerator)*pow(int(value.denominator), -1, prime) % prime


def reduced(poly, prime):
    return nmod_poly([residue(c, prime) for c in poly.coeffs()], prime)


def verify_residues(f, bound):
    quartics = (
        (2*X**4-4*X**3+6*X**2-4*X+1, 113, 108, 93, 4*X**3-6*X**2+9*X-3),
        (X**4-2*X**3+X**2+5, 29, 23, 12, (4*X**3-6*X**2+X+5)/9),
        (18*X**4-36*X**3+18*X**2-1, 47, 40, 36, -12*X**3+18*X**2-3*X-1),
    )
    irr = [g for g, n in bound.factor()[1]]
    large, = [g for g in irr if g.degree() == 28]
    table = [(X+1, 29, 28, None), (X-2, 29, 2, None), (2*X-1, 29, 15, None)]
    table += [(g, p, a, b) for g, p, a, b, _ in quartics]+[(large, 79, 49, 36)]
    assert {str(g) for g in irr} == {str(g) for g, _, _, _ in table} | {str(X), str(X-1)}
    distinct = squarefree(bound*bound(X+1)*bound(X-1)*bound(1-X)*X*(X-1))
    for g, p, a, b in table:
        S = reduced(distinct, p)
        assert S.degree() == distinct.degree() and S.gcd(S.derivative()).degree() == 0
        gp = reduced(g, p)
        assert gp(a) == 0 and gp.derivative()(a) != 0
        coeffs = [0]*(f.degrees()[1]+1)
        for (i, j), c in f.terms():
            coeffs[j] = (coeffs[j]+residue(c, p)*pow(a, i, p)) % p
        candidates = reduced(bound, p).gcd(nmod_poly(coeffs, p))
        for v in {0, 1, a, (1-a) % p, (a-1) % p, (a+1) % p}:
            if candidates(v) == 0:
                candidates = candidates//nmod_poly([-v, 1], p)
        assert candidates.degree() == int(b is not None)
        if b is not None:
            assert candidates(b) == 0

    for g, p, a, b, psi in quartics:
        assert not (g(psi) % g) and reduced(psi, p)(a) == b
    rows, ncols = component(31, ('u12', 'u12', 't31'), 5)
    mat = nmod_mat(len(rows), ncols, 79)
    vals = {c: int(c.subs({Z: 49, W: 36})) % 79 for row in rows for c in row.values()}
    for i, row in enumerate(rows):
        for j, c in row.items():
            mat[i, j] = vals[c]
    assert (len(rows), ncols, mat.rank()) == (285, 195, 195)
    return [(g, psi) for g, _, _, _, psi in quartics]


def check_quartic(g, psi):
    a = sp.Symbol('a')

    def expr(p):
        return sum(sp.Rational(str(c))*a**j for j, c in enumerate(p.coeffs()))

    h = expr(g)
    z0, w0 = a, expr(psi)

    def evaluate(value):
        n, d = sp.cancel(value).as_numer_denom()
        return sp.rem(sp.rem(n, h, a)*sp.invert(sp.rem(d, h, a), h, a), h, a)

    rho = evaluate(z0*(w0-1)*(z0-w0-1)/(w0*(z0-1)*(z0-w0+1)))
    _, gram, mixed, curve = native_blocks((0, 1, z0, w0))
    fixed = {U[5]: 0, arrow((2, 0)): 1, arrow((2, 1)): 1, arrow((3, 1)): 1, arrow((3, 0)): rho}
    variables = [v for v in U+T+Q if v not in fixed]
    block = gram.xreplace(fixed)*mixed.inv().T.applyfunc(evaluate)*curve.xreplace(fixed)-mixed
    equations = []
    for entry in block:
        s = sum(sp.rem(c, h, a)*sp.prod(v**k for v, k in zip(variables, ex))
                for ex, c in sp.Poly(entry, *variables).terms() if c)
        if s != 0:
            equations.append(sp.Poly(s, a, *variables, domain=sp.QQ).clear_denoms()[1].as_expr())
    iv = sp.symbols('b0:5')
    equations.extend(x*y-1 for x, y in zip(U[:5], iv))
    source = ('ring R=(0,a),('+','.join(map(str, variables+list(iv)))+'),dp;minpoly='+
              encode(sp.Poly(h, a).monic().as_expr())+';ideal I='+','.join(map(encode, equations))+
              ';ideal G=std(I);print("RESULT");print(reduce(1,G));')
    assert singular(source) == '0'


if __name__ == '__main__':
    curve, candidates = coordinate_conditions()
    for factor, other_root in verify_residues(curve, candidates):
        check_quartic(factor, other_root)
    print('PASS: all noncentral five-edge spectra excluded, including the three quartic fibres.')
