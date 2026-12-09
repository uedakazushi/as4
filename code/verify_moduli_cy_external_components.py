"""Single-external CY images and the zero-volume diagonal branch of S4_22."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_cy_one_commutator_double_split_diagonal_nonisotropic import RR as DD, ss
from verify_cy_one_commutator_double_split_isotropic import (
    imagea, imagen, aa, bb, cc, x, R, normal, hh, dd,
)
from verify_cy_one_commutator_double_split_external_both import F
from verify_cy_one_commutator_double_split_nonisotropic import (
    RR as DN, p, q, r, kap, CASES,
)
from verify_moduli_central_binary_component import mu_matrix, vectorize


def check_tangent(name, coeff, point, expected, field=sp.QQ_I):
    def exact(matrix):
        return DomainMatrix.from_Matrix(matrix.applyfunc(sp.expand)).convert_to(field).to_sparse()
    def flatten(matrix):
        return exact(vectorize(matrix.to_Matrix()))
    relation = coeff.subs(point)
    M = exact(mu_matrix(relation))
    K, Q = M.nullspace().transpose(), M.transpose().nullspace()
    Q2 = exact(relation.T).nullspace()
    free = [j for j in range(16) if j not in exact(relation.T).rref()[1]]
    columns = []
    for j in range(6):
        for word in free:
            delta = sp.zeros(16,6)
            delta[word,j] = 1
            columns.append(flatten(Q*exact(mu_matrix(delta))*K))
    theta = DomainMatrix.hstack(*columns)
    vectors = []
    for a in range(4):
        for b in range(4):
            E = sp.zeros(4)
            E[a,b] = 1
            action = sp.kronecker_product(E,sp.eye(4)) + sp.kronecker_product(sp.eye(4),E)
            vectors.append(flatten(Q2*exact(action*relation)))
    orbit = DomainMatrix.hstack(*vectors)
    parameters = DomainMatrix.hstack(*[flatten(Q2*exact(coeff.diff(v).subs(point))) for v in point])
    ranks = M.rank(), theta.rank(), orbit.rank(), parameters.rank(), orbit.hstack(parameters).rank()
    assert ranks == expected, ranks
    print(name, ranks)


def main():
    t = sp.Symbol("t", nonzero=True)
    change = sp.diag(1,t**2,t,t)
    S = sp.kronecker_product(change,change)
    general = F.subs(imagen, simultaneous=True).subs({v:t*t*v for v in [aa,bb,cc]})
    arc = (S*general*S.T/t**4).applyfunc(sp.cancel)
    assert arc.subs(t,0) == F.subs(imagea, simultaneous=True)
    check_tangent("H_n", R.subs(normal("nC")), {ss:4,hh:3,dd:2}, (44,42,15,3,18))
    check_tangent("DD1", DD, {ss:2}, (44,44,15,1,16))
    H = sp.diag(1,1,t,1/t)
    twisted = sp.kronecker_product(sp.eye(4), H.inv())*DN.subs(CASES["C"])
    check_tangent("DN5 twisted", twisted, {ss:2,hh:3,dd:5,t:1}, (44,42,14,4,18))


if __name__ == "__main__":
    main()
