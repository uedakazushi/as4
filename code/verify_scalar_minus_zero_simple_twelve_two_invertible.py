"""Exclude two invertible stars at a twelve-arrow flat point in characteristic zero."""
from flint import fmpq_mpoly_ctx

from verify_scalar_minus_zero_simple_ten_invertible_sources import conic_direction
from verify_scalar_minus_zero_simple_ten_singular_sources import cofactors, pencil
from verify_scalar_minus_zero_simple_twelve_dense_spectral import (
    R as spectral_ring, rank_four_conditions, s, t, w, z,
)


shape_ring = fmpq_mpoly_ctx.get(('s', 't', 'u'))
S, T, U = shape_ring.gens()
ONE = shape_ring.constant(1)


def restrict_conic(poly, degree):
    numerator = 1+U
    denominator = 1+U**2
    result = shape_ring.constant(0)
    for (i, j, k, l), value in poly.terms():
        result += value*numerator**(i+j)*U**j*denominator**(degree-i-j)*S**k*T**l
    return result


def spectral_degree(poly):
    return max(i+j for (i, j, k, l), _ in poly.terms())


def remove_units(poly, opened):
    if not poly:
        return poly
    while not (factor := poly.gcd(opened)).is_constant():
        poly = poly/factor
    return poly/poly.leading_coefficient()


def substitute(poly, index, numerator, denominator):
    degree = poly.degrees()[index]
    groups = {}
    for powers, value in poly.terms():
        key = list(powers)
        exponent = key[index]
        key[index] = 0
        groups.setdefault(exponent, {})[tuple(key)] = value
    return sum(shape_ring.from_dict(terms)*numerator**exponent*denominator**(degree-exponent)
               for exponent, terms in groups.items())


def check():
    conic_direction()
    data = pencil(dense=True)
    common = (s*t+s+t)*w**2*(w-1)**2*z**2*(z-1)**2*(z-w)**2
    cof = cofactors(data[-1], ring=spectral_ring, expected_common=common)
    degree = max(map(spectral_degree, cof))
    a, b, c, alpha, beta = [restrict_conic(f, degree) for f in cof]
    den = 1+U**2
    zn = 1+U
    wn = U*zn
    spec = den*zn*wn*(zn-den)*(wn-den)*(zn-wn)*(zn+wn-den)*(zn-wn-den)*(zn-wn+den)
    spec *= (den+zn+wn)*(3*den-zn-wn)*(3*zn-wn-den)*(3*wn-zn-den)
    opened = spec*S*T*(S+1)*(T+1)*(S+T)*(S*T+S+T)*alpha*beta
    # A square-free product gives the same open after all substitutions.
    opened = product_of_factors(opened)
    traces = [remove_units(a-den*b, opened), remove_units(c-U**2*b, opened)]
    quartic = U**4+1
    multiplier = (1+U)*quartic
    assert traces[0]-traces[1] == -2*U*(S-U)*(U**2*(S+U)+T*multiplier)
    mixed = rank_four_conditions(data, cof)[:3]
    equations = traces+[remove_units(restrict_conic(f, spectral_degree(f)), opened) for f in mixed]
    for index, num, divider, expected in [(0, U, ONE, quartic), (1, -U**2*(S+U), multiplier, ONE)]:
        units = substitute(opened, index, num, divider)*divider
        rows = [remove_units(substitute(f, index, num, divider), units) for f in equations]
        base = rows[0]
        assert base.degrees()[1-index] == 1
        divisor = None
        for row in rows[2:]:
            value = remove_units(base.resultant(row, 1-index), units)
            divisor = value if divisor is None else divisor.gcd(value)
        assert divisor == expected
    # At u^4=-1 the factorization forces s=u or s=-u, without division.
    for value, constant in [(U, U**3-U**2+U+1), (-U, -U**3-U**2+U-1)]:
        # In QQ[u,t]/(quartic) the second substitution tests divisibility
        # by linear. Find a forcing linear equation and verify the open vanishes at its root.
        rows = [substitute(f, 0, value, ONE) % quartic for f in equations]
        assert any(row.degrees()[1] == 1 and not substitute(row, 1, -constant, 2*ONE) % quartic
                   and row.derivative(1).gcd(quartic).is_constant() for row in rows if row)
        assert not substitute(substitute(opened, 0, value, ONE), 1, -constant, 2*ONE) % quartic
    print('PASS: two invertible stars are impossible, including both branches above u^4=-1.')


def product_of_factors(poly):
    result = shape_ring.constant(1)
    for factor, _ in poly.factor()[1]:
        result *= factor
    return result


if __name__ == '__main__':
    check()
