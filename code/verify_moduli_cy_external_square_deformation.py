"""Verify the top and Schur identities for the CY single-outer Segre deformation."""
import sympy as sp

from verify_cy_one_commutator_segre_two_squares_external import A, C, J, Km, U


def main():
    # SL(2) on the second factor puts any chosen line in the c direction.
    u, x, y, z, q0, q1, q2 = sp.symbols("u x y z q0 q1 q2")
    quad = sp.diag(1, -u**2)
    sym = sp.Matrix([[x, y], [y, z]])
    j2 = sp.Matrix([[0, 1], [-1, 0]])
    plane = sp.eye(4)[:, [0, 2]]
    opposite = sp.eye(4)[:, [1, 3]]
    mixed_a = sp.kronecker_product(quad, sym+j2)
    mixed_b = plane*sym*plane.T + 2*plane*quad*opposite.T
    q = sp.zeros(16, 1)
    q[0], q[5], q[10], q[15] = 1, -u**2, q0, q2
    q[11] = q[14] = q1/2
    embedding = U[:, :4].row_join(q).row_join(Km)
    e = sp.eye(6)
    for mixed, gamma in (
        (mixed_a, sp.Rational(1, 8)-2*quad.det()*(sym+j2).det()),
        (mixed_b, sp.Rational(1, 8)),
    ):
        b = sp.Matrix.hstack(sp.zeros(4, 1), mixed, sp.zeros(4, 1))
        schur = C+gamma*J-b.T*A.inv()*b
        assert (schur-gamma*(e[:, 0]*e[:, 5].T+e[:, 5]*e[:, 0].T)).applyfunc(sp.expand).is_zero_matrix
        b = b.col_join(e[:, 5].T)
        coeff = sp.diag(A, 0).row_join(b).col_join(b.T.row_join(C+gamma*J))
        top = sp.Matrix(list(embedding*coeff*embedding.T))
        cycle = [4*(index % 64)+index//64 for index in range(256)]
        assert (top+top[cycle, :]).applyfunc(sp.expand).is_zero_matrix
    print("PASS: all 256 signed cyclic identities and both full Schur formulas for arbitrary right quadratic.")


if __name__ == "__main__":
    main()
