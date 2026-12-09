"""Generic spectral obstruction for a full-kernel rank-two star on twelve arrows."""
from itertools import combinations
from math import comb

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat

from verify_scalar_minus_zero_simple_four_binary_projection import OPEN_POLY, RING, encode, singular
from verify_scalar_minus_zero_simple_one_binary import OPEN, W, Z
from verify_scalar_minus_zero_simple_ten_singular_sources import (
    SHAPE, VARIABLES, cofactors, fibre_module, multiply, pencil, scale, subtract,
)


R = fmpq_mpoly_ctx.get(('z', 'w', 's', 't'))
z, w, s, t = R.gens()
ONE = R.constant(1)
ZERO = R.constant(0)
S2 = -(Z-1)*(Z-W+1)**2/((W-1)*(Z-W-1)**2)
T2 = -(Z-1)*(Z-W+1)**2/((Z-W)*(W+Z-1)**2)


def poly(value):
    return fmpq_mpoly(encode(sp.cancel(value)), R)


def diagonal(entries):
    return [[entries[i] if i == j else ZERO for j in range(3)] for i in range(3)]


def rank_drop(data, cof):
    units = ('('+str(OPEN_POLY)+')*s*t*(s+1)*(t+1)*(s+t)*(s*t+s+t)*(1+z+w)')
    src = ('LIB "elim.lib";ring R=0,(s,t,z,w),dp;short=0;ideal I='+','.join(map(str, cof))+
           ';ideal G=std(sat(I,ideal('+units+'))[1]);print("RESULT");'+
           'print(reduce((w-1)*(z-w-1)^2*s+(z-1)*(z-w+1)^2,G));'+
           'print(reduce((z-w)*(w+z-1)^2*t+(z-1)*(z-w+1)^2,G));')
    assert singular(src).splitlines() == ['0', '0']
    module = fibre_module(data, None, {SHAPE: S2, sp.Symbol('t'): T2})
    src = ('LIB "elim.lib";ring R=0,(z,w),dp;short=0;module M='+module+
           ';module A=gen(1);ideal J=matrix(modulo(A,M));ideal G=std(sat(J,ideal(('+
           str(OPEN_POLY)+')*(z+w+1)))[1]);print("RESULT");print(reduce((z-w)^2-2*(z+w)+1,G));')
    assert singular(src) == '0'


def rank_four_conditions(data, cof):
    a, h, m, p, y, _ = data

    def at_cofactors(matrix):
        return [[sum(poly(matrix[i, j].diff(v))*c for v, c in zip(VARIABLES, cof))
                 for j in range(3)] for i in range(3)]

    h, m = at_cofactors(h), at_cofactors(m)
    a = [[poly(a[i, j]) for j in range(3)] for i in range(3)]
    den = sp.prod(sp.denom(sp.factor(v)) for v in p+y)
    x = diagonal([poly(den*pi/yi) for pi, yi in zip(p, y)])
    p, y = [diagonal([poly(den*c) for c in v]) for v in (p, y)]
    l = poly(den)
    identity = scale(diagonal([ONE]*3), cof[3]*cof[4]*l*l)
    rhs = subtract(identity, multiply(y, list(zip(*h)), p, m))
    other = subtract(identity, multiply(h, y, list(zip(*m)), p))
    determinant = a[0][0]*a[1][1]-a[0][1]**2
    first = [a[1][1]*r[0]-a[0][1]*r[1] for r in rhs]
    second = [a[0][0]*r[1]-a[0][1]*r[0] for r in rhs]
    u = [[first[2]+first[0], first[2]+second[0], first[2]],
         [first[2]+second[0], second[2]+second[1], second[2]],
         [first[2], second[2], ZERO]]
    signs = ((1, 1, -1), (1, 1, 1), (-1, 1, 1))

    def energy(matrix):
        return multiply(x, [[signs[i][j]*matrix[i][j] for j in range(3)] for i in range(3)], x)

    # The remaining free scalar multiplies nn^T. Eliminate it without choosing a pivot.
    desired = sum(subtract(scale(other, determinant*l*l), multiply(a, energy(u))), [])
    multiplier = sum(multiply(a, energy([[ONE]*3 for _ in range(3)])), [])
    conditions = sum(subtract(multiply(u, a), scale(rhs, determinant)), [])
    conditions += [desired[i]*multiplier[j]-desired[j]*multiplier[i] for i, j in combinations(range(9), 2)]
    units = poly(sp.prod(OPEN))*s*t*(s+1)*(t+1)*(s+t)*determinant
    result = []
    for h in conditions:
        if not h:
            continue
        while not (factor := h.gcd(units)).is_constant():
            h = h/factor
        h = h/h.leading_coefficient()
        if h not in result:
            result.append(h)
    assert len(result) == 30
    return result


def coefficients(h):
    groups = {}
    for (i, j, k, l), c in h.terms():
        groups.setdefault((k, l), {})[i, j] = c
    return {m: RING.from_dict(v) for m, v in groups.items()}


def monomials(bound):
    return [(i, d-i) for d in range(bound+1) for i in range(d+1)]


def test_rank(rows):
    prime = 32003
    cols = {m: i for i, m in enumerate(monomials(8))}
    arrays = []
    for row in rows:
        deg = max(sum(m) for m in row)
        vals = {}
        for m, c in row.items():
            v = c(3, 7)
            vals[m] = int(v.numerator)*pow(int(v.denominator), -1, prime) % prime
        for i, j in monomials(8-deg):
            arrays.append({cols[k+i, l+j]: v for (k, l), v in vals.items()})
    matrix = nmod_mat(len(arrays), len(cols), prime)
    for i, row in enumerate(arrays):
        for j, v in row.items():
            matrix[i, j] = v
    assert (len(arrays), len(cols), matrix.rank()) == (111, 45, 35)


def special_points():
    z, w = RING.gens()
    s1 = (1-z, w-1)
    s2 = ((1-z)*(z-w+1)**2, (w-1)*(z-w-1)**2)
    t2 = ((1-z)*(z-w+1)**2, (z-w)*(w+z-1)**2)

    def degenerate_shape(a, b):
        return ((a, b), (-a, a+b))

    return (degenerate_shape(*s1), (s2, t2), degenerate_shape(w*s1[0], z*s1[1]),
            degenerate_shape(w*s2[0], z*s2[1]))


def expansion(row, point, degree):
    # Taylor coefficients in s=s0(1+u), t=t0(1+v), with a common spectral denominator.
    (a, b), (c, e) = point
    ds, dt = max(i for i, j in row), max(j for i, j in row)
    output = {m: RING.constant(0) for m in monomials(degree)}
    for (i, j), val in row.items():
        term = val*a**i*b**(ds-i)*c**j*e**(dt-j)
        for u, v in output:
            if u <= i and v <= j:
                output[u, v] += comb(i, u)*comb(j, v)*term
    return output


def field_rank(rows):
    """Row reduction over QQ(z,w), cancelling polynomial contents after each elimination."""
    pivots = {}
    for row in rows:
        for j in sorted(pivots):
            if not row[j]:
                continue
            val, other = row[j], pivots[j]
            row = [x*other[j]-y*val for x, y in zip(row, other)]
            nonzero = [x for x in row if x]
            if not nonzero:
                break
            content = nonzero[0]
            for x in nonzero[1:]:
                content = content.gcd(x)
            row = [x/content for x in row]
        first = next((j for j, val in enumerate(row) if val), None)
        if first is not None:
            pivots[first] = row
    return len(pivots)


def jet_dimensions(rows, cof):
    points = special_points()
    numeric = [tuple(a(3, 7)/b(3, 7) for a, b in point) for point in points]
    assert len(set(numeric)) == 4 and all(u and v for u, v in numeric)
    for point, order, dim in zip(points, (3, 1, 0, 0), (5, 3, 1, 1)):
        for c in cof[3:]:
            assert not expansion(coefficients(c), point, 0)[0, 0]
        mons = monomials(order)
        local_rows = []
        for row in rows:
            vals = expansion(row, point, order)
            for i, j in mons:
                local = [vals.get((k-i, l-j), RING.constant(0)) for k, l in mons]
                if any(local):
                    local_rows.append(local)
        assert len(mons)-field_rank(local_rows) == dim


def check():
    data = pencil(dense=True)
    common = (s*t+s+t)*w**2*(w-1)**2*z**2*(z-1)**2*(z-w)**2
    cof = cofactors(data[-1], ring=R, expected_common=common)
    assert all(max(k+l for (i, j, k, l), _ in c.terms()) <= 2 for c in cof)
    rank_drop(data, cof)
    rows = [coefficients(h) for h in rank_four_conditions(data, cof)]
    jet_dimensions(rows, cof)
    test_rank(rows)
    print('PASS: the rank-drop conic and the nonzero rank-four spectral obstruction hold over QQ.')


if __name__ == '__main__':
    check()
