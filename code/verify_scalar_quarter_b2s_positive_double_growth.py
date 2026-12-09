"""Compute the original relation ranks on all four double-root B2s positive sheets."""
from functools import cache
from itertools import product

import sympy as sp

from exact_gaussian_rational_function import GaussianRationalFunctionField
from scalar_quarter_b2s_ex335_positive_graph import bulk_coordinates, positive_graph
from verify_scalar_quarter_u111_positive_double_growth import echelon


def evaluator(field, images):
    @cache
    def power(axis, exponent):
        return images[axis]**exponent

    def evaluate(poly):
        result = field.zero
        for index, coefficient in poly.to_dict().items():
            term = field(coefficient)
            for axis, exponent in enumerate(index):
                if exponent:
                    term *= power(axis, exponent)
            result += term
        return result
    return evaluate


def check_sheet(sign, exceptional, R, words, principal, rows):
    parameter = sp.Symbol("s", real=True)
    field = GaussianRationalFunctionField(parameter)
    s, i = field(parameter), field(sp.I)
    if exceptional:
        values = [sign*i*4/3, field(-4)/3, field.zero, (i+sign)/4, s, i]
    else:
        h = (4*s + sign + i)/(3*(s - (sign+i)/4))
        values = [h, 3*h*h/4, field.zero, s, field.zero, i]
        evaluate = evaluator(field, tuple(values))
        delta, bnum, _, ynum, _ = bulk_coordinates(R)
        assert evaluate(bnum) == values[1]*evaluate(delta)
        values[4] = evaluate(ynum)/evaluate(delta)**3

    evaluate = evaluator(field, tuple(values))
    assert evaluate(principal) and not any(map(evaluate,rows))
    assert 4*values[1] == 3*values[0]**2
    pairs = ["".join(pair) for pair in product("uvst", repeat=2)]
    relations = echelon(({j:evaluate(words[a+b]) for j,b in enumerate(pairs)}
                         for a in pairs), field.zero)
    assert len(relations) == 6

    def shifts(degree):
        for position in range(degree-1):
            suffixes = 4**(degree-position-2)
            for prefix in range(4**position):
                for suffix in range(suffixes):
                    for row in relations:
                        yield {(16*prefix+j)*suffixes+suffix:q for j,q in row.items()}

    for degree, rank in ((3,44),(4,219)):
        assert len(echelon(shifts(degree),field.zero)) == rank


if __name__ == "__main__":
    graph = positive_graph()
    for sign in (1,-1):
        for exceptional in (False,True):
            check_sheet(sign, exceptional, *graph)
    print("PASS all four double-root B2s positive sheets have degree-four dimension at least 37")
