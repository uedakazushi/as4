"""Three exact tangents for the full-support order-ten atlas, and the Clifford untwist."""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_semisimple_orders_five_ten import source, dense_coefficients, H, Q, T, u


def evaluate(point, expression, field):
    root = field.unit
    numerator, denominator = sp.cancel(sp.sympify(expression).subs(point)).as_numer_denom()

    def polynomial_value(polynomial):
        return sum(field.convert(coefficient)*root**exponent
                   for (exponent,), coefficient in sp.Poly(polynomial, u, domain=sp.QQ).terms())

    return polynomial_value(numerator)/polynomial_value(denominator)


def model(parameters, field):
    point = dict(zip((H, Q, T), parameters))
    formulas = dense_coefficients()
    values = [evaluate(point, formulas[index], field) for index in range(14)]
    assert all(values)
    word_coefficients = {}
    for index, (_, _, orbit) in enumerate(source(10)[0]):
        for word, phase in orbit:
            word_coefficients[word] = values[index]*field.unit**(phase//2)
    top = DomainMatrix.from_dok({(4*a+b, 4*c+d): value for (a,b,c,d), value in word_coefficients.items()},
                                (16, 16), field)
    transposed = top.transpose()
    pivots = transposed.rref()[1]
    assert len(pivots) == 6
    return transposed.extract(range(16), pivots), word_coefficients


def clifford_untwist(coefficients, field):
    # g=(-nu)^4 has eigenvalues u^2, u^8, u^6, u^4 in atlas order.
    weights = (2, 8, 6, 4)
    by_multiset = {}
    entries = {}
    for word in product(range(4), repeat=4):
        a, b, c, d = word
        coefficient = coefficients.get(word, field.zero)
        untwisted = coefficient*field.unit**(weights[b]+2*weights[c]+3*weights[d])
        if untwisted:
            entries[4*a+b, 4*c+d] = untwisted
        multiset = tuple(sorted(word))
        assert by_multiset.setdefault(multiset, untwisted) == untwisted
    flattened = DomainMatrix.from_dok(entries, (16, 16), field)
    for degree in range(0, 10, 2):
        columns = [4*a+b for a, b in product(range(4), repeat=2)
                   if (weights[a]+weights[b])%10 == degree]
        assert flattened.extract(range(16), columns).rank() == (2 if degree == 0 else 1)


if __name__ == "__main__":
    field = sp.QQ.alg_field_from_poly(sp.Poly(sp.cyclotomic_poly(10, u), u), "u")
    for parameters in [(-1, 2, 2), (-1, 2, -4), (2, 2, 2)]:
        relation, top = model(parameters, field)
        assert theta_ranks(relation) == (44, 44)
        if parameters == (-1, 2, 2):
            clifford_untwist(top, field)
        print(f"{parameters}: rank(mu), rank(Theta) = (44, 44)")
    print("PASS: all three order-ten full-support components, including the Clifford identification.")
