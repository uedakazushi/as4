"""Vertical curvature and the two exclusions for the nilpotent flag (2,1,1)."""
from itertools import combinations_with_replacement

import sympy as sp
from verify_scalar_minus_one_odd_remaining_rank_five import signs


SKEW = [(1, 2), (2, 0), (0, 1), (0, 3), (1, 3), (2, 3)]
SYMMETRIC = list(combinations_with_replacement(range(4), 2))
INDEX = {pair: j for j, pair in enumerate(SYMMETRIC)}
COEFFICIENTS = sp.symbols("a:o")
X = sp.eye(3)[:, 0]


def gram():
    matrix = sp.zeros(5)
    for value, (r, s) in zip(COEFFICIENTS, combinations_with_replacement(range(5), 2)):
        matrix[r, s] = matrix[s, r] = value
    return matrix


def flag_basis():
    forms = [sp.zeros(4) for _ in range(3)]
    for index, form in enumerate(forms):
        form[index, 0] = form[0, index] = 1
    return forms


def vertical_curvature(forms, matrix):
    basis = sp.Matrix([[form[r, s] for form in forms] for r, s in SYMMETRIC])
    tensor = basis * matrix * basis.T

    def entry(r, s, u, v):
        return tensor[INDEX[tuple(sorted((r, s)))], INDEX[tuple(sorted((u, v)))]]

    return sp.Matrix([[entry(r, v, s, u) - entry(r, u, s, v)
                       for u, v in SKEW[3:]] for r, s in SKEW])


def check_odd():
    def odd(word):
        return sum((-1)**index * signs.get(word[:index] + (3,) + word[index+1:], 0)
                   for index, letter in enumerate(word) if letter == 0)

    actual = sp.Matrix([[sp.Rational(odd((r, s, u, v)) + odd((s, r, u, v)), 2)
                         for u, v in SKEW] for r, s in SYMMETRIC])
    expected = sp.zeros(10, 6)
    expected[0, 0], expected[1, 1], expected[2, 2] = -2, -1, -1
    assert actual == expected


def check_no_vertical_square():
    forms = flag_basis()
    columns = []
    for label in ("p", "q"):
        form = sp.zeros(4)
        for r, s in SYMMETRIC[:-1]:
            form[r, s] = form[s, r] = sp.Symbol(f"{label}{r}{s}")
        forms.append(form)
        columns.append(form[:3, 3])
    matrix = gram()
    vertical = vertical_curvature(forms, matrix)
    coupling = sp.Matrix.hstack(*columns)
    assert (vertical[3:, :] - coupling * matrix[3:, 3:] * coupling.T).applyfunc(sp.expand).is_zero_matrix
    xi = sp.Matrix(sp.symbols("X:3"))
    rhs = sp.zeros(3, 1)
    for j, column in enumerate(columns):
        vector = matrix[:3, 3+j].copy()
        vector[0] /= 2
        value = X * vector.dot(xi) + vector * xi[0]
        rhs += column.cross(value)
    substitutions = dict.fromkeys(matrix[3:, 3:], 0)
    assert (vertical[:3, :].subs(substitutions)*xi - rhs).applyfunc(sp.expand).is_zero_matrix


def check_rank_one_projection():
    _, _, _, _, e, _, _, h, i, _, k, l, m, n, o = COEFFICIENTS
    alpha, beta = sp.symbols("alpha beta")
    xt = sp.zeros(4)
    xt[0, 3] = xt[3, 0] = 1
    forms = flag_basis() + [xt, sp.diag(0, alpha, beta, 1)]
    vertical = vertical_curvature(forms, gram())
    assert vertical == sp.Matrix([[0, 0, 0], [-k, 0, -n*beta], [h, n*alpha, 0],
                                  [m-e, -i, -l], [-i, -o*alpha, 0], [-l, 0, -o*beta]])
    first = vertical.subs(beta, 0)
    assert first.extract([3, 5], [0, 2]).det() == -l**2
    assert first[:, 2].subs(l, 0).is_zero_matrix
    both = vertical.subs({alpha: 1, beta: 1})
    assert both.extract([1, 2], [1, 2]).det() == n**2
    assert both.extract([4, 5], [1, 2]).det() == o**2
    both = both.subs({n: 0, o: 0})
    assert both.extract([3, 4], [0, 1]).det() == -i**2
    assert both.extract([3, 5], [0, 2]).det() == -l**2
    assert both[:, 1:].subs({i: 0, l: 0}).is_zero_matrix


def check_flag_change():
    # Matrix of a general change of basis on H preserving kx.
    a, c, e, f, g, h, j = sp.symbols("a c e f g h j")
    linear = sp.Matrix([[a, c, e], [0, f, g], [0, h, j]])
    u = sp.Matrix(sp.symbols("u:3"))
    b, d, scale = sp.symbols("b d lambda", nonzero=True)
    image_u = linear*u
    target_u = d*image_u/scale
    shift = b*image_u/scale
    change = sp.eye(4)
    change[:3, :3], change[:3, 3], change[3, 3] = linear, shift, d

    def binary(prefix):
        values = sp.symbols(f"{prefix}:3")
        return sp.Matrix([[values[0], values[1]], [values[1], values[2]]])

    def generators(q, r, mixed):
        first, second = sp.zeros(4), sp.zeros(4)
        first[3, 3] = 1
        first[1:3, 1:3], second[1:3, 1:3] = q, r
        second[:3, 3], second[3, :3] = mixed, mixed.T
        return first, second

    q, r = binary("q"), binary("r")
    first, second = generators(q, r, u)
    action = linear[1:, 1:]
    short_shift, short_u = shift[1:, :], image_u[1:, :]
    target_r = (action*r*action.T + short_shift*short_u.T + short_u*short_shift.T)/scale
    target_q = (action*q*action.T + short_shift*short_shift.T - b*target_r)/d**2
    p_new, s_new = generators(target_q, target_r, target_u)
    for source, predicted in [(first, d**2*p_new + b*s_new), (second, scale*s_new)]:
        residual = change*source*change.T - predicted
        assert all(sp.expand(residual[i, j]) == 0 for i, j in SYMMETRIC
                   if i != 0 or j == 3)


def check_trace_obstruction():
    s, y = sp.symbols("s y")
    for negative_dimension in (0, 1):
        quadratic = (y - 1)**2 + 3 - 2*negative_dimension
        denominator = 1 - 2*s + (6 - 2*negative_dimension)*s**2 - 2*s**3 + s**4
        assert sp.expand(s**2 * quadratic.subs(y, s + 1/s) - denominator) == 0
        assert sp.discriminant(quadratic, y) < 0


if __name__ == "__main__":
    check_odd()
    check_no_vertical_square()
    check_rank_one_projection()
    check_flag_change()
    check_trace_obstruction()
    print("PASS: odd mixed columns, universal vertical blocks, rank-one projection minors, flag changes, and trace obstruction")
