"""Exact rank-six test for the regular nilpotent reversal-odd operator."""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp


def symmetric_form(coefficients):
    matrix = sp.zeros(4)
    for (i, j), value in coefficients.items():
        matrix[i, j] = matrix[j, i] = value
    return matrix


def model():
    pairs = list(combinations(range(4), 2))
    selected = ((0, 2), (0, 3), (1, 3), (2, 2), (2, 3), (3, 3))
    forms = [symmetric_form(terms) for terms in (
        {(0, 2): 1, (1, 1): -2}, {(0, 3): 1, (1, 2): -1},
        {(1, 3): 1}, {(2, 2): 1}, {(2, 3): 1}, {(3, 3): 1})]

    def odd(word):
        return sum((-1)**j * sp.LeviCivita(*(word[:j] + (letter - 1,) + word[j+1:]))
                   for j, letter in enumerate(word) if letter)

    def mixed(a, b, c, d):
        return (odd((a, b, c, d)) + odd((b, a, c, d))) * sp.Rational(1, 2)

    cross = sp.Matrix([[mixed(a, b, c, d) for c, d in pairs] for a, b in selected])
    assert cross.det() != 0
    for a, b in product(range(4), repeat=2):
        assert [mixed(a, b, c, d) for c, d in pairs] == [
            sum(form[a, b] * cross[i, j] for i, form in enumerate(forms))
            for j in range(6)]
    values = sp.symbols("v:21")
    gram = sp.zeros(6)
    for (i, j), val in zip(combinations_with_replacement(range(6), 2), values):
        gram[i, j] = gram[j, i] = val

    def row(a, b):
        return sp.Matrix([q[a, b] for q in forms])

    def even(a, b, c, d):
        return (row(a, b).T * gram * row(c, d))[0]

    curvature = sp.Matrix([[even(a, d, b, c) - even(a, c, b, d) for c, d in pairs]
                           for a, b in pairs])
    inverse = cross.inv()
    equations = (gram * inverse.T * curvature * inverse - sp.eye(6)).applyfunc(sp.expand)
    for k, target in ((1, 1), (2, 3), (3, 4)):
        shift = sp.Matrix(4, 4, lambda i, j: int(i == j + k))
        action = sp.Matrix([[(shift*h + h*shift.T)[a, b] for h in forms] for a, b in selected])
        assert all(sum((q*action[i, j] for i, q in enumerate(forms)), sp.zeros(4))
                   == shift*h+h*shift.T for j, h in enumerate(forms))
        deriv = action * gram + gram * action.T
        assert deriv[0, target] == (2 if k == 2 else 1) * values[0]
        assert deriv[0, 0] == 0
        if k > 1:
            assert deriv[0, 1] == 0
        if k > 2:
            assert deriv[0, 3] == 0
    return values, equations


def verify():
    v, eq = model()
    zero = {v[0]: 0}
    for j, k, index, coeff in ((0, 5, 1, -1), (1, 4, 6, 1), (2, 5, 2, sp.Rational(1, 2))):
        assert eq[j, k].subs(zero) == coeff * v[index]**2
        zero[v[index]] = 0
    assert eq[5, 5].subs(zero) == -1

    expressions = {v[0]: 1, v[1]: 0, v[3]: 0, v[4]: 0}
    steps = ((8, 0, 4), (7, 1, 5), (13, 2, 4), (16, 3, 4),
             (10, 0, 1), (19, 5, 4), (9, 1, 4), (6, 0, 5),
             (18, 4, 4), (12, 3, 5), (15, 0, 3), (11, 2, 5),
             (14, 2, 2), (5, 0, 2), (17, 0, 0), (20, 5, 3))
    for target, j, k in steps:
        equation = sp.expand(eq[j, k].xreplace(expressions))
        variable = v[target]
        coefficient = equation.diff(variable)
        assert coefficient and not coefficient.free_symbols
        solution = -equation.subs(variable, 0) / coefficient
        expressions = {key: sp.sympify(value).subs(variable, solution)
                       for key, value in expressions.items()}
        expressions[variable] = solution
    assert sp.expand(eq[1, 1].xreplace(expressions)) == -6*v[2]**3-1
    assert sp.expand(eq[3, 3].xreplace(expressions)) == -2*v[2]**3-1


if __name__ == "__main__":
    verify()
    print("PASS the native Jordan 4 mixed block, three normalizing flows, all constant pivots and both contradictions")
