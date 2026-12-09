"""Exact boundary identities completing the ordinary double-split CY projection."""
import sympy as sp

from verify_cy_one_commutator_double_split_cross_adjacent import normal as adjacent, pp, zz
from verify_cy_one_commutator_double_split_cross_single import normal as single
from verify_cy_one_commutator_double_split_diagonal_nonisotropic import normal as diagonal, ss
from verify_cy_one_commutator_double_split_external_both import F, g, normal as outer, x
from verify_cy_one_commutator_double_split_triple_decomposable import normal as triple, u, w


def coefficient_identity(source, specialization, target):
    for name in [*x, g]:
        value = sp.sympify(source[name]).subs(specialization, simultaneous=True)
        assert sp.cancel(value-target[name]) == 0, name


def main():
    coefficient_identity(triple(), {ss: sp.Rational(1, 4), u: 16*pp**2*zz, w: 1/(4*pp)}, adjacent())
    coefficient_identity(diagonal(), {ss: sp.I/4}, single())
    t = sp.Symbol("t")
    moving = sp.diag(t, 1, t, 1)
    swap = sp.eye(4)[:, [1, 0, 2, 3]]
    change = sp.diag(4*sp.I, 1, 4*sp.I, 1)*swap*moving
    change2 = sp.kronecker_product(change, change)
    top = (change2*F.subs(single())*change2.T/change.det()).applyfunc(sp.cancel)
    endpoint = F.subs(outer())
    assert top.subs(t, 0) == endpoint and endpoint.rank() == 6
    print("PASS: TD1 to DA1, DD1 to DC9, and the full rank-six DC9 to DE2 top.")


if __name__ == "__main__":
    main()
