"""Rank certificate for the order-three marking of the zero horizontal block."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks


def check():
    prime = 97
    mark = (1, 1, 35, 61)
    assert (35**2 + 35 + 1) % prime == 0 and 35**2 % prime == 61
    diagonal = (2, 3, 4)
    d, j = 7, 5
    # After diagonal rescaling the three-dimensional kernel is Hesse–Sklyanin.
    cubes = (sp.prod(diagonal), (d + 1)**3, (d - 1)**3)
    assert sp.prod(cubes) and sum(cubes)**3 != 27 * sp.prod(cubes)
    words = sp.eye(16)

    def word(left, right):
        return words[:, 4 * left + right]

    columns = [word(0, i) + word(i, 0) for i in range(1, 4)]
    for i, coefficient in enumerate(diagonal):
        left, right = (i + 1) % 3 + 1, (i + 2) % 3 + 1
        relation = coefficient * word(i+1, i+1) + (d+1)*word(left, right) + (d-1)*word(right, left)
        columns.append(relation + (j if i == 0 else 0) * word(0, 0))
    twist = sp.diag(*(pow(mark[i % 4], -1, prime) for i in range(16)))
    relations = DomainMatrix.from_Matrix(twist * sp.Matrix.hstack(*columns)).convert_to(sp.GF(prime))
    assert theta_ranks(relations) == (44, 43)
    print("PASS: smooth Hesse cubic, cyclic marking, ranks (44,43) modulo 97")


if __name__ == "__main__":
    check()
