"""Exclude singular missing-source stars in both ten-arrow supports over QQ."""
from itertools import permutations

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_scalar_minus_zero_simple_four_binary_projection import OPEN_POLY, RING, encode, singular
from verify_scalar_minus_zero_simple_one_binary import OPEN, Q, SPECTRUM, W, Z, arrow, native_blocks


SHAPE, ALPHA, BETA = sp.symbols('s a b')
VARIABLES = (*Q, ALPHA, BETA)
R = fmpq_mpoly_ctx.get(('z', 'w', 's'))
z, w, s = R.gens()
ONE = R.constant(1)
ZERO = R.constant(0)


def poly(expr):
    return fmpq_mpoly(encode(sp.cancel(expr)), R)


def pencil(dense=False):
    _, gram, mixed, curve = native_blocks(SPECTRUM)
    star, triangle = (0, 1, 2), (5, 4, 3)
    h, m = gram.extract(star, triangle), curve.extract(triangle, star)
    p = [1/mixed[i, j] for i, j in zip(star, triangle)]
    y = [1/mixed[j, i] for i, j in zip(star, triangle)]
    fixed = {}
    for i in star:
        plus, = [j for j in star if j != i and m[i, j] == h[j, i]]
        minus, = [j for j in star if j != i and m[i, j] == -h[j, i]]
        total = ALPHA/y[i]-h[i, i]
        difference = BETA/p[i]-m[i, i]
        fixed[h[plus, i]] = (total+difference)/2
        fixed[h[minus, i]] = (total-difference)/2
    h, m = h.xreplace(fixed), m.xreplace(fixed)
    a = sp.Matrix([[1, 0, -1], [0, SHAPE, -SHAPE], [-1, -SHAPE, 1+SHAPE]])
    if dense:
        t = sp.Symbol('t')
        a = sp.Matrix([[-1-SHAPE, 1, SHAPE], [1, -1-t, t], [SHAPE, t, -SHAPE-t]])
    top = a*sp.diag(*p)*m+h*sp.diag(*y)*a
    n = sp.ones(3, 1)
    assert (top*n).applyfunc(sp.cancel) == sp.zeros(3, 1)
    assert (n.T*top).applyfunc(sp.cancel) == sp.zeros(1, 3)
    return a, h, m, p, y, top


def cofactors(top, variables=VARIABLES, ring=R, expected_common=None):
    rows = []
    for i in range(2):
        for j in range(2):
            coefficients = [sp.factor(top[i, j].diff(v)) for v in variables]
            den = sp.lcm_list([sp.denom(c) for c in coefficients])
            assert all(any(sp.cancel(f/u).is_number for u in OPEN) for f, _ in sp.factor_list(den)[1])
            rows.append([fmpq_mpoly(encode(sp.cancel(c*den)), ring) for c in coefficients])
    result = []
    for j in range(5):
        cols = [k for k in range(5) if k != j]
        determinant = ring.constant(0)
        for perm in permutations(range(4)):
            term = ring.constant(int(sp.LeviCivita(*perm)))
            for i, k in enumerate(perm):
                term *= rows[i][cols[k]]
            determinant += term
        result.append((-1)**j*determinant)
    common = result[0]
    for entry in result[1:]:
        common = common.gcd(entry)
    if expected_common is None:
        expected_common = s*w**2*(z-1)**2
    assert common/common.leading_coefficient() == expected_common/expected_common.leading_coefficient()
    return [entry/common for entry in result]


def diag(v):
    return [[v[i] if i == j else ZERO for j in range(3)] for i in range(3)]


def multiply(*matrices):
    result = matrices[0]
    for other in matrices[1:]:
        result = [[sum(result[i][k]*other[k][j] for k in range(3))
                   for j in range(3)] for i in range(3)]
    return result


def subtract(a, b):
    return [[a[i][j]-b[i][j] for j in range(3)] for i in range(3)]


def scale(a, value):
    return [[c*value for c in row] for row in a]


def conditions(data, cof, missing, variables=VARIABLES, scale_indices=(3, 4),
               signs=((1, 1, -1), (1, 1, 1), (-1, 1, 1))):
    a, h, m, p, y, _ = data

    def evaluate(mat):
        return [[sum(poly(mat[i, j].diff(v))*value for v, value in zip(variables, cof))
                 for j in range(3)] for i in range(3)]

    h, m = evaluate(h), evaluate(m)
    a = [[poly(a[i, j]) for j in range(3)] for i in range(3)]
    common_den = sp.prod(sp.denom(sp.factor(c)) for c in p+y)
    l = poly(common_den)
    x = diag([poly(pi*common_den/yi) for pi, yi in zip(p, y)])
    inv_y = diag([poly(1/yi) for yi in y])
    p, y = [diag([poly(c*common_den) for c in vec]) for vec in (p, y)]
    identity = diag([ONE]*3)
    d = cof[scale_indices[0]]*cof[scale_indices[1]]
    t = subtract(scale(identity, d*l*l), multiply(y, list(zip(*h)), p, m))
    # s L^2 Y B Y at the cofactor scale, before adding a multiple of nn^T.
    u = [[ZERO for _ in range(3)] for _ in range(3)]
    u[0][2] = u[2][0] = s*t[2][0]
    u[1][2] = u[2][1] = t[2][1]
    u[0][0] = u[0][2]+s*t[0][0]
    u[0][1] = u[1][0] = u[0][2]+t[0][1]
    u[1][1] = u[1][2]+t[1][1]

    def energy(entries):
        return multiply(x, [[signs[i][j]*entries[i][j] for j in range(3)]
                            for i in range(3)], x)

    other = subtract(scale(identity, d*l*l), multiply(h, y, list(zip(*m)), p))
    if missing in (None, (3, 1)):
        pivot = multiply(a, energy([[ONE]*3 for _ in range(3)]))[0][0]
        assert all(any((poly(u)/f).is_constant() for u in OPEN if poly(u) % f == ZERO)
                   for f, _ in pivot.factor()[1])
        shift = s*l*l*other[0][0]-multiply(a, energy(u))[0][0]
    else:
        pivot = ONE
        i, j = (0, 1) if missing == (3, 0) else (1, 2)
        shift = -u[i][j]
    u = [[pivot*c+shift for c in row] for row in u]
    e = energy(u)
    rows = subtract(multiply(u, a), scale(t, s*pivot))
    rows += subtract(multiply(a, e), scale(other, s*l*l*pivot))
    # Last block, at its homogeneous cubic scale.
    rows += subtract(multiply(list(zip(*h)), e), scale(multiply(inv_y, u, list(zip(*m)), p), -l))
    polys = [h[2][0]] if missing == (3, 1) else []
    polys.extend(c for row in rows for c in row)
    result = []
    units = poly(sp.prod(OPEN))*s*(s+1)
    for val in polys:
        if not val:
            continue
        while not (common := val.gcd(units)).is_constant():
            val = val/common
        val = val/val.leading_coefficient()
        if val not in result:
            result.append(val)
    return result


def spectral_rows(polys, bound):
    rows = []
    for h in polys:
        coeffs = {}
        for (i, j, k), c in h.terms():
            coeffs.setdefault(k, {})[i, j] = c
        coeffs = {k: RING.from_dict(v) for k, v in coeffs.items()}
        for j in range(bound-max(coeffs)+1):
            rows.append({j+k: v for k, v in coeffs.items()})
    return rows


def spectral_vectors(rows):
    return ','.join('+'.join(f'({v})*gen({1+j})' for j, v in row.items()) for row in rows)


def spectral_projection(polys, bound, expected_rows):
    rows = spectral_rows(polys, bound)
    assert len(rows) == expected_rows
    source = ('LIB "elim.lib";ring R=0,(z,w),dp;short=0;option(redSB);module M='+spectral_vectors(rows)+
              ';module A=gen(1);ideal J=matrix(modulo(A,M));ideal G=std(sat(J,ideal('+
              str(OPEN_POLY)+'))[1]);print("RESULT");print(reduce((1+z+w)^2,G));')
    assert singular(source) == '0'


def centroid_shape(cof):
    specialized = [h.compose(-w-1, w, s) for h in cof]
    assert not specialized[3]
    g = specialized[0]
    for h in specialized[1:]:
        g = g.gcd(h)
    expected = (w*w-1)**2+(2*w+1)**2*s
    assert g/g.leading_coefficient() == expected/expected.leading_coefficient()
    # Coprimeness alone would miss isolated common zeros in the (w,s)-plane.
    residual = []
    units = w*(w-1)*(w+1)*(w+2)*(2*w+1)
    for entry in specialized[1:3]:
        q = entry/g
        while not (factor := q.gcd(units)).is_constant():
            q = q/factor
        residual.append(q/q.leading_coefficient())
    assert residual[0]-residual[1] == 2*(1-w)


def fibre_module(data, missing, choice):
    a, h, m, p, y, _ = data
    specialize = lambda matrix: matrix.applyfunc(lambda v: sp.factor(v.xreplace(choice)))
    a, h, m = [specialize(mat) for mat in (a, h, m)]
    p, y = [specialize(sp.diag(*v)) for v in (p, y)]
    _, gram, _, curve = native_blocks(SPECTRUM)
    triangle = (5, 4, 3)
    b = gram.extract(triangle, triangle)
    e = p*curve.extract(triangle, triangle)*p
    k, f = p*m*y, y*a*y
    extra = []
    if missing == (3, 1):
        extra.append(h[2, 0])
    elif missing is not None:
        b, e = [mat.xreplace({arrow(missing): 0}) for mat in (b, e)]
    variables = [*VARIABLES, *sorted(b.free_symbols, key=str)]
    top = a*p*m+h*y*a
    one = sp.eye(3)*ALPHA*BETA
    linear = [top[i, j] for i in range(2) for j in range(2)]+extra
    quadratic = list(a*e+h*k.T-one)+list(h.T*k+b*f-one)
    columns = {(3, 4): 0}
    rows = []
    for equations, multiples in ((linear, [(i,) for i in range(5)]), (quadratic, [()])):
        for equation in equations:
            terms = {}
            for powers, v in sp.Poly(equation, *variables).terms():
                if v:
                    word = tuple(k for k, n in enumerate(powers) for _ in range(n))
                    terms[word] = sp.factor(v)
            if not terms:
                continue
            den = sp.lcm_list([sp.denom(c) for c in terms.values()])
            terms = {k: encode(sp.factor(v*den)) for k, v in terms.items()}
            for multiple in multiples:
                rows.append('+'.join('('+v+')*gen('+str(1+columns.setdefault(
                    tuple(sorted(multiple+word)), len(columns)))+')' for word, v in terms.items()))
    assert len(rows) == (43 if extra else 38)
    assert len(columns) == (20 if missing in ((3, 0), (1, 0)) else 21)
    return ','.join(rows)


def centroid_fibre(data, missing):
    choice = {Z: -W-1, SHAPE: -(W*W-1)**2/(2*W+1)**2}
    module = fibre_module(data, missing, choice)
    # Keep denominators as well as numerators, because z=w when 2w+1=0.
    factors = [sp.factor(v.xreplace(choice)).as_numer_denom() for v in (*OPEN, SHAPE, 1+SHAPE)]
    units = sp.factor(sp.prod(v for pair in factors for v in pair))
    source = ('LIB "elim.lib";ring R=0,(w),dp;short=0;module M='+module+
              ';module A=gen(1);ideal J=matrix(modulo(A,M));ideal G=std(sat(J,ideal('+
              encode(units)+'))[1]);print("RESULT");print(reduce(1,G));')
    assert singular(source) == '0'


def check():
    data = pencil()
    cof = cofactors(data[-1])
    centroid_shape(cof)
    for missing, bound, count in (((3, 0), 4, 13), ((1, 0), 4, 13), ((3, 1), 5, 15)):
        spectral_projection(conditions(data, cof, missing), bound, count)
        centroid_fibre(data, missing)
    print('PASS: every singular missing-source star on the two ten-arrow supports is excluded.')


if __name__ == '__main__':
    check()
