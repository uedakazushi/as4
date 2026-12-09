"""Ambient tangent at the two primitive scalar Jordan (2,1,1) points."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_quadruple31_quarter import coordinate_basis


def relation_point():
    basis, _ = coordinate_basis((2, 1, 1), sp.I)
    # (O), epsilon=delta=1 at (A,B)=(2,3).
    coefficients = sp.zeros(30, 1)
    entries = {7: -2*sp.I, 9: 2, 12: 1, 13: sp.I, 15: 3, 17: 1, 26: 1, 27: 1}
    for j, value in entries.items():
        coefficients[j] = value
    flattening = (basis * coefficients).reshape(16, 16)
    assert flattening.rank() == 6
    inverse_twist = sp.eye(4)
    inverse_twist[0, 1] = -sp.Rational(1, 4)
    columns = flattening[:, [1, 2, 3, 6, 7, 11]]
    return sp.kronecker_product(sp.eye(4), inverse_twist) * columns


if __name__ == "__main__":
    relation = relation_point()
    for point in (relation, relation.conjugate()):
        rational = DomainMatrix.from_Matrix(point).convert_to(sp.QQ_I)
        assert rational.rank() == 6
        assert theta_ranks(rational) == (44, 44)
    print("Both conjugate Jordan (2,1,1) points over QQ(i): rank(mu,Theta)=(44,44).")
