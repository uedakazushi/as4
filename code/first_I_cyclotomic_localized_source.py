"""Polynomial source normalization by declared S21 units only."""
import math
from flint import fmpz_poly
from first_I_cyclotomic_field import CF, fold
from first_I_cyclotomic_PID_probe import source_data, UNIT_POLYNOMIAL


def data(scratch, model='original', target_unit=None):
    columns, targets, monomials = source_data(scratch, model)
    unit = fold(UNIT_POLYNOMIAL)
    if model == 'original':
        inverse_square = unit.inverse()*unit.inverse()
        targets = [{m: c*inverse_square for m, c in target.items()} for target in targets]
    if target_unit is not None:
        multiplier = fold(target_unit)
        assert multiplier
        norm = multiplier.u*multiplier.u-multiplier.u*multiplier.v+multiplier.v*multiplier.v
        while norm.degree() > 0:
            g = norm.gcd(unit.u)
            assert g.degree() > 0, 'undeclared target multiplier'
            norm //= g
        assert multiplier.d.degree() == 0
        targets = [{m: c*multiplier for m, c in target.items()} for target in targets]
    factors, normalized = [], []
    for polynomial in columns:
        common = fmpz_poly([])
        for c in polynomial.values():
            common = common.gcd(c.u).gcd(c.v)
            if common.degree() == 0:
                break
        factor = fmpz_poly([1])
        while common.degree() > 0:
            g = common.gcd(unit.u)
            if g.degree() < 1:
                break
            factor *= g
            common //= g
        inverse = CF(factor).inverse()
        output = {m: c*inverse for m, c in polynomial.items()}
        assert all(c.d.degree() == 0 for c in output.values())
        factors.append(CF(factor).encode())
        normalized.append(output)
    assert all(c.d.degree() == 0 for p in normalized+targets for c in p.values())
    return normalized, targets, monomials, factors


def source(scratch, model='original', quadrics_only=False):
    assert not quadrics_only
    return data(scratch, model)[:3]
