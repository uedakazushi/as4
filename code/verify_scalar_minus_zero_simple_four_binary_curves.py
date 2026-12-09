"""Noncentral flat four-edge curves and their exceptional eight-arrow fibers."""
from itertools import combinations

import sympy as sp
from verify_scalar_minus_zero_simple_four_binary_supports import PAIRED, SIX
from verify_scalar_minus_zero_simple_no_binary import OPEN
from verify_scalar_minus_zero_simple_one_binary import (
    ARROWS, FractionField, Q, U, W, Z, arrow, hilbert, native_blocks,
    normalized_system, relations, run_singular, spectrum, strip_units,
)

R = sp.Symbol('r')
AUX = sp.Symbol('iv')
DEN = 1 + R**2
CONIC = (0, 1, R*(R+1)/DEN, (R+1)/DEN)
OPEN_R = (R, R-1, R+1, DEN)
QUARTIC = R**4 + 1


def quadratic_pencils():
    p, d, h, x = sp.symbols('p d h x')
    z, w = (1+h+p*d)/2, (1+h-p*d)/2
    _, gram, mixed, curve = native_blocks((0, 1, z, w))
    fixed = {arrow(e): 0 for e in ARROWS if e not in PAIRED}
    fixed.update({U[0]: 0, U[5]: 0, Q[0]: p, Q[1]: Q[2]+d})
    block = (1, 2, 3, 4)
    g, o, c = (m.xreplace(fixed).extract(block, block) for m in (gram, mixed, curve))
    diagonal = (o.T*o.inv()).applyfunc(sp.cancel)
    shift = ((c-g)*o.inv()).applyfunc(sp.cancel)
    assert diagonal.is_diagonal() and shift.is_diagonal()
    polys = [sp.cancel(o[i, 3-i]*(diagonal[i, i]*x**2+shift[i, i]*x-1)) for i in range(4)]
    assert all((g*o.inv().T)[i, j] != 0 for i, j in combinations(range(4), 2))
    disc = -d*d*p*p + d*d + h*h + p*p - 1
    assert all(sp.expand(sp.discriminant(f, x)-disc) == 0 for f in polys)
    for i, j in combinations(range(4), 2):
        # Distinct constant-to-leading ratios on the spectral open.
        alpha, beta = (sp.Poly(polys[k], x) for k in (i, j))
        det = alpha.LC()*beta.TC()-beta.LC()*alpha.TC()
        assert strip_units(det, {p, d, h, p*d-1, p*d+1}) == 1
    A = p**2*(d*d-1)*(d*d+h*h-1)
    B = (p*p-1)*(p*p*d*d-d*d-h*h)
    targets = (A, B, (p*d+1)**2*((p+d)**2+h*h),
               (p*d-1)**2*((p-d)**2+h*h), B, A)
    for (i, j), target in zip(combinations(range(4), 2), targets):
        assert sp.expand(sp.resultant(polys[i], polys[j], x)-target) == 0


def core_coefficients():
    b = -R/DEN
    return {Q[0]: 1, Q[1]: R*R/DEN, Q[2]: 1/DEN,
            U[1]: 1/b, U[2]: b, U[3]: b, U[4]: b**3,
            arrow((0, 1)): 1, arrow((2, 3)): 1,
            arrow((1, 0)): -b*b, arrow((3, 2)): b*b}


def six_coefficients(sign):
    z = (W-1)/(2*W-1)
    s = sign*W*z
    a, b = s*(W-1)/W, s*W/(W-1)
    return {Q[0]: a+b, Q[1]: a, Q[2]: b,
            U[1]: 1/s, U[2]: s, U[3]: s, U[4]: s**3,
            arrow((0, 1)): 1, arrow((0, 2)): 1, arrow((1, 0)): s*s,
            arrow((1, 2)): a, arrow((2, 3)): 1, arrow((3, 2)): -s*s}


def numerator(expr):
    return sp.cancel(expr).as_numer_denom()[0]


def certify_curves():
    _, units, _, equations = spectrum(False)
    free, polys = normalized_system(equations, units, 30, PAIRED, False)
    z, w = CONIC[2:]
    sub = {Z: z, W: w, Q[0]: 1, Q[1]: Q[2]+z-w}
    for term in OPEN:
        assert strip_units(term.subs(sub, simultaneous=True), set(OPEN_R)) == 1
    variables = free + [Q[2], R, AUX]
    opened = set(OPEN_R) | set(free)
    constraints = [strip_units(f.subs(sub, simultaneous=True), opened) for f in polys]
    targets = [numerator(v-f) for v, f in core_coefficients().items() if v in variables]
    run_singular(variables, constraints+[AUX*sp.prod(opened)-1], targets)

    free, polys = normalized_system(equations, units, 30, SIX, False)
    s = U[3]
    targets = [(2*W-1)*Z-W+1, (2*W-1)**2*s*s-W**2*(W-1)**2,
               U[1]*s-1, U[2]-s, U[4]-s**3, W*Q[1]-s*(W-1),
               (W-1)*Q[2]-s*W, Q[0]-Q[1]-Q[2], arrow((1, 0))-s*s,
               arrow((3, 2))+s*s, arrow((1, 2))-Q[1]]
    run_singular(free+list(Q)+[Z, W, AUX], polys+[AUX*sp.prod(units)*sp.prod(free)-1], targets)


def extension_constraints():
    names, gram, mixed, curve = native_blocks(CONIC)
    extension = {}
    for start, end in [((0, 1), (2, 3)), ((2, 3), (0, 1))]:
        arcs = [arrow((i, j)) for i in start for j in end]
        free = arcs[1:]
        sub = {sp.Symbol(name): 0 for name in names}
        sub.update(core_coefficients())
        sub.update({v: v for v in free})
        sub[arcs[0]] = 1
        flat = gram.xreplace(sub)*mixed.inv().T*curve.xreplace(sub)-mixed
        units = set(OPEN_R) | set(free)
        constraints = [strip_units(f, units) for f in flat if f != 0]
        targets = [1]
        if start == (0, 1):
            extension = dict(zip(arcs, (1, -R-1/R, (R-1/R)/2, R*R)))
            targets = [QUARTIC]+[numerator(v-extension[v]) for v in free]
        run_singular(free+[R, AUX], constraints+[AUX*sp.prod(units)-1], targets)
    return extension


def check_algebra(roots, params, field, convert, reduce, expected):
    names, gram, mixed, curve = native_blocks(roots)
    values = {sp.Symbol(n): 0 for n in names}
    values.update(params)
    assert all(reduce(v) != 0 for k, v in params.items() if k not in Q)
    g = gram.xreplace(values)
    assert (g*mixed.inv().T*curve.xreplace(values)-mixed).applyfunc(reduce).is_zero_matrix
    matrix = relations(roots, g)
    rels = [[(j//4, j%4, convert(matrix[j, i])) for j in range(16) if matrix[j, i]]
            for i in range(6)]
    assert hilbert(rels, field, len(expected)-1)[0] == expected


def hilbert_obstructions():
    field = FractionField([R])
    check_algebra(CONIC, core_coefficients(), field, field.from_sympy, sp.cancel, [1, 4, 10, 20, 37])
    field = FractionField([W])
    roots = (0, 1, (W-1)/(2*W-1), W)
    for sign in (-1, 1):
        check_algebra(roots, six_coefficients(sign), field, field.from_sympy, sp.cancel, [1, 4, 10, 20, 37])

    ext = extension_constraints()
    assert sp.Poly(QUARTIC, R).is_irreducible
    field = sp.QQ.alg_field_from_poly(sp.Poly(QUARTIC, R), 'alpha')

    def red(expr):
        num, den = sp.cancel(expr).as_numer_denom()
        return sp.rem(num*sp.invert(den, QUARTIC, R), QUARTIC, R)

    def convert(expr):
        return field.new([field.dom.from_sympy(c) for c in sp.Poly(red(expr), R).all_coeffs()])

    assert all(red(v) != 0 for v in OPEN_R)
    check_algebra(CONIC, core_coefficients() | ext, field, convert, red, [1, 4, 10, 20, 35, 59])


if __name__ == '__main__':
    quadratic_pencils()
    certify_curves()
    hilbert_obstructions()
    print('PASS: noncentral paired cycles, six-arrow curves and all one-way eight-arrow extensions')
