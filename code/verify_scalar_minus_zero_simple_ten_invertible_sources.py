"""Exclude the two-invertible-source conic for both ten-arrow supports over QQ."""
from itertools import combinations

import sympy as sp
from flint import fmpq_poly

from verify_scalar_minus_zero_simple_one_binary import (
    EDGES, Q, SPECTRUM, W, Z, arrow_supports, native_blocks, spectral_terms, spectrum,
)
from verify_scalar_minus_zero_simple_six_binary_cycle import diagonal_minors


def conic_direction():
    _, gram, mixed, curvature = native_blocks(SPECTRUM)
    inverse = mixed.inv().T
    t = sp.Symbol('t')
    z = (1+t)/(1+t*t)
    subs = {Z: z, W: t*z}
    assert sp.cancel((Z*(Z-1)+W*(W-1)).subs(subs)) == 0
    rows = []
    for vertex in (2, 3):
        star = [i for i, e in enumerate(EDGES) if vertex in e]
        triangle = [i for i in range(6) if i not in star]
        sign = sp.diag(*[1 if EDGES[i][0] == vertex else -1 for i in star])
        left = (gram.extract(star, triangle)*inverse.extract(triangle, star)*sign)
        right = inverse.extract(star, triangle)*curvature.extract(triangle, star)*sign
        trace = (left+right).trace().subs(subs)
        rows.append(sp.Matrix([sp.factor(trace.diff(v)) for v in Q]))
    cross = rows[0].cross(rows[1])
    scalar = 4*(1+t*t)**2/(t*(t-1)**2*(t+1)**2)
    assert (cross-scalar*sp.Matrix([1+t*t, 1, t*t])).applyfunc(sp.cancel) == sp.zeros(3, 1)


def necessary_gcd(minors, index):
    t = fmpq_poly([0, 1])
    den, z, w = 1+t*t, 1+t, t*(1+t)
    open_polynomial = t*(t-1)*(t+1)*den
    for v in (z, w, z-den, w-den, w-z, w+z-den, w-z-den, w-z+den):
        open_polynomial *= v
    rows = []
    for h in minors:
        terms = list(h.terms())
        degrees = {(sum(k[2:5]), k[5]) for k, _ in terms}
        top = max(i for i, j in degrees)
        if top not in (3, 4):
            continue
        low = top-(2 if index == 61 else 3)
        expected = {(top, 0), (low, 0), (low if index == 61 else low+1, 1)}
        if degrees != expected:
            continue
        height = max(k[0]+k[1] for k, _ in terms)
        row = [fmpq_poly([]) for _ in range(3)]
        for (a, b, i, j, k, r), c in terms:
            column = 0 if i+j+k == top else (1 if r else 2)
            row[column] += c*z**a*w**b*den**(height-a-b+i)*t**(2*k)
        rows.append(row)
    divisor = None
    for x, y, zrow in combinations(rows, 3):
        minor = (x[0]*(y[1]*zrow[2]-y[2]*zrow[1])+x[1]*(y[2]*zrow[0]-y[0]*zrow[2])+
                 x[2]*(y[0]*zrow[1]-y[1]*zrow[0]))
        if not minor:
            continue
        if divisor is None:
            divisor = minor
            while (common := divisor.gcd(open_polynomial)).degree() > 0:
                divisor = divisor//common
        else:
            divisor = divisor.gcd(minor)
        if divisor.degree() == 0:
            break
    assert divisor is not None and divisor.degree() == 0
    return len(rows)


def check():
    conic_direction()
    _, units, group, equations = spectrum(False)
    graphs = arrow_supports(63, spectral_terms(equations, units), group)
    for index, normalization, count in (
        (61, {(1, 2), (2, 1), (1, 3)}, 28),
        (62, {(1, 3), (3, 2), (2, 1)}, 22),
    ):
        minors, _, _ = diagonal_minors(graphs[index], normalization)
        assert necessary_gcd(minors, index) == count
    print('PASS: both ten-arrow supports have a singular outgoing-missing star at every flat point.')


if __name__ == '__main__':
    check()
