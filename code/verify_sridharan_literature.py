"""Compare the two zero-leading alpha presentations with HVZ, Theorem 5.5.

Work in Q(i)[t,b,c,d]. After factoring out the central regular t,
the brackets of b,c,d are (H_d,H_b,H_c)/t in cyclic order.
The three central relations and the three remaining brackets suffice.
"""
from itertools import combinations

from sympy import I, Matrix, diff, expand, symbols


t, b, c, d = symbols("t b c d")
source_variables = (t, b, c, d)


def compare_row(case, potential, images, target_brackets):
    generator_matrix = Matrix(images).jacobian(source_variables)
    determinant = generator_matrix.det().simplify()
    assert determinant != 0, f"Singular generator change in case {case}"
    cyclic_pairs = ((b, c, d), (c, d, b), (d, b, c))

    def bracket(left, right):
        return expand(sum(
            (diff(left, u) * diff(right, v) - diff(left, v) * diff(right, u))
            * diff(potential, w)
            for u, v, w in cyclic_pairs
        ))

    results = [bracket(images[i], images[j]) for i, j in combinations(range(4), 2)]
    assert all(expand(result - target) == 0
               for result, target in zip(results, target_brackets)), (case, results)
    print(f"HVZ case {case}: 6 relations agree; determinant = {determinant}")


def main():
    # The target generators in each row are (t,x,y,z); {t,-}=0.
    x, y, z = (b + I*c)/2, -(b - I*c)/2, I*d
    compare_row(1, t*(b**2 + c**2 + d**2), (t, x, y, z),
                (0, 0, 0, t*z, -2*t*x, 2*t*y))
    x, y, z = d, b, c
    compare_row(5, t*b*c + t**2*d, (t, x, y, z),
                (0, 0, 0, t*y, -t*z, t**2))


if __name__ == "__main__":
    main()
