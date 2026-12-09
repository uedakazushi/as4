"""Full automorphism twists of the exceptional-volume diagonal CY point."""
import sympy as sp

from verify_cy_one_commutator_double_split_diagonal_exceptional_volume import RR, F, normal
from verify_moduli_semisimple_two_two_torus import torus_family
from verify_moduli_cy_external_components import check_tangent


def main():
    field = sp.QQ.algebraic_field(sp.sqrt(-3))
    t = sp.Symbol("t", nonzero=True)
    H = sp.diag(1,t,t,1)
    S = sp.kronecker_product(H,H)
    top = F.subs(normal())
    assert all(sp.simplify(a) == 0 for a in S*top*S.T - t**2*top)
    twisted = sp.kronecker_product(sp.eye(4),H.inv())*RR
    check_tangent("DX1 twisted", twisted, {t:1}, (44,45,14,1,15), field)

    for relation, planes, trace in [(RR, [(0,3),(1,2)], 1),
                                    (torus_family(2), [(0,2),(1,3)], 0)]:
        for plane in planes:
            inside = [4*i+j for i in plane for j in plane]
            outside = [i for i in range(16) if i not in inside]
            basis = relation[outside,:].nullspace()
            assert len(basis) == 1
            B = (relation[inside,:]*basis[0]).reshape(2,2)
            assert sp.simplify(B.det()) != 0
            assert sp.simplify((B.inv()*B.T).trace()) == trace
    print("PASS: DX1 exact ranks (44,45,14,1,15); eigenspace traces DX1=1, ST1=0.")


if __name__ == "__main__":
    main()
