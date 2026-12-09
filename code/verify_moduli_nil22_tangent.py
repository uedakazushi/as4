"""Exact uniform Grassmann tangent upper bound for the nilpotent (2,2) source.

The normalizations h1=g1=-2 are equivalent to P=S=1.  Pivot indices
chosen at L=0 work over the entire Laurent parameter ring.  AS
regularity and containment in the 19-dimensional component are separate theorems.
"""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import relation_matrix
from verify_moduli_central_binary_component import mu_matrix, vectorize


u, v, t = sp.symbols("u v t")
field = sp.QQ_I.frac_field(u, v, t)
minor_rows = [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 13, 14, 15, 16, 17, 18, 19,
              20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 32, 34, 37, 38, 39, 40,
              41, 43, 44, 46, 47, 56, 57]
minor_columns = [0, 1, 2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 18, 20,
                 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 35, 36, 37,
                 38, 39, 40, 41, 43, 45, 51, 55, 56]


def exact(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(field).to_sparse()


def complement(size, pivots):
    return [j for j in range(size) if j not in pivots]


def kernel_basis(size, pivots, free, pivot_coordinates):
    basis = sp.zeros(size, len(free))
    coordinates = pivot_coordinates.to_Matrix()
    for k, j in enumerate(pivots):
        basis[j, :] = -coordinates[k, :]
    for k, j in enumerate(free):
        basis[j, k] = 1
    return exact(basis)


def main():
    R = relation_matrix([
        {(2, 2): -2, (0, 0): 2},
        {(3, 3): v, (1, 1): -u},
        {(0, 2): -2, (2, 0): 2, (1, 1): 2},
        {(1, 3): u, (3, 1): -u, (0, 0): 2},
        {(1, 0): 1, (0, 1): sp.I},
        {(3, 0): 2, (0, 3): -2*sp.I, (2, 1): 2*sp.I,
         (1, 2): -2, (0, 1): t},
    ])
    M = exact(mu_matrix(R))
    M0 = exact(mu_matrix(R.subs(t, 0)))
    pivot_rows = list(M0.transpose().rref()[1])
    pivot_cols = list(M0.rref()[1])
    free_rows = complement(64, pivot_rows)
    free_cols = complement(48, pivot_cols)
    pivot = M.extract(pivot_rows, pivot_cols)
    assert pivot.shape == (44, 44)
    assert pivot.det() == field.from_sympy(2**24 * sp.I * u**11 * v**3)
    inverse = pivot.inv()
    K = kernel_basis(48, pivot_cols, free_cols,
                     inverse * M.extract(pivot_rows, free_cols))
    Q = kernel_basis(64, pivot_rows, free_rows,
                     (M.extract(free_rows, pivot_cols) * inverse).transpose()).transpose()
    assert (M * K).is_zero_matrix and (Q * M).is_zero_matrix
    # The unit pivot and the identity blocks give bases after every specialization.
    pivots2 = list(exact(R.subs(t, 0).T).rref()[1])
    chart_det = exact(R).extract(pivots2, list(range(6))).det()
    assert len(chart_det.numer) == 1 and next(iter(chart_det.numer))[2] == 0
    free2 = complement(16, pivots2)
    derivatives = []
    for j in range(6):
        for word in free2:
            delta = sp.zeros(16, 6)
            delta[word, j] = 1
            entries = Q * exact(mu_matrix(delta)) * K
            derivatives.append(exact(vectorize(entries.to_Matrix())))
    theta = DomainMatrix.hstack(*derivatives)
    assert theta.shape == (80, 60)
    det = theta.extract(minor_rows, minor_columns).det()
    expected = (-1 + sp.I) * v**6 / (64 * u**10)
    assert det == field.from_sympy(expected)
    print(f"PASS all L: rank(mu)=44; tangent 41-minor {expected}.")


if __name__ == "__main__":
    main()
