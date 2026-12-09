"""Central marked lines in the even, one-commutator stratum."""
import sympy as sp
from flint import fmpq

from verify_moduli_cy_external_components import check_tangent
from verify_scalar_minus_two_even_secant_twisted_cubic_growth import advance


A = sp.symbols('A:5')
B = sp.symbols('B:5')
k, e = sp.symbols('k e')


def relations(deformation):
    # Columns are the six coordinates of the dual multiplication, in x,z,a,b order.
    f = k+deformation
    words = [(0, 0), (0, 1), (0, 3), (1, 1), (1, 2)]
    matrix = sp.zeros(16, 6)
    for col, (i, j) in enumerate(words):
        matrix[4*i+j, col] = matrix[4*j+i, col] = 1
    matrix[2, :] = matrix[8, :] = deformation*matrix[5, :]
    matrix[7, :] = matrix[13, :] = f*matrix[0, :]
    matrix[11, 1] = matrix[14, 1] = deformation*f
    matrix[11, 5], matrix[14, 5] = 1, -1
    for col in range(5):
        matrix[10, col], matrix[15, col] = A[col], B[col]
    return matrix


def special_points():
    family = relations(0)
    point = dict(zip(A+B, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29)))
    for value, expected in [(3, (44, 36, 15, 11, 23)), (0, (44, 36, 15, 10, 22))]:
        numeric = family.subs({**point, k: value})
        dual = numeric.T.nullspace()
        rows = [{divmod(j, 4): fmpq(int(c.p), int(c.q)) for j, c in enumerate(column) if c}
                for column in dual]
        dims, right = [1, 4], [{i: fmpq(1)} for i in range(4)]
        for _ in range(2, 6):
            dim, right = advance(dims[-1], dims[-2], right, rows)
            dims.append(dim)
        assert dims == [1, 4, 6, 4, 1, 0]
        if value:
            check_tangent('one marked centre', family, {**point, k: value}, expected, field=sp.QQ)
        else:
            check_tangent('two marked centres', family.subs(k, 0), point, expected, field=sp.QQ)


def smoothing():
    matrix = relations(e)
    assert matrix[[0, 1, 3, 5, 6, 11], :].det() == 1
    x, y = sp.symbols('X Y')
    f = k+e
    binary = sp.Matrix([x*y**3, x*x*y*y, f*y**4, x**3*y, e*x**4, 0])
    images = list(matrix*binary)
    # Multiplying a cubic by the central x or z is ordinary Y or X multiplication.
    cubic = [x*y*y, x*x*y, e*x**3, f*y**3]
    for j, word in enumerate(cubic):
        assert sp.expand(images[j]-y*word) == 0
        assert sp.expand(images[4+j]-x*word) == 0
    assert sp.expand(images[11]-e*f*x**2*y**2) == 0


if __name__ == '__main__':
    smoothing()
    special_points()
