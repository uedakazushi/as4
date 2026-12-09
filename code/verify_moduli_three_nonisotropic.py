"""Five components from order-three markings on nonisotropic three-commutator CY algebras."""

from argparse import ArgumentParser
from itertools import combinations, product
from math import gcd
import sympy as sp

from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_biform import K, quadrics, tensor_quad
from verify_cy_three_commutators_reduction import Y
from verify_moduli_nil22_retwists import theta_ranks


def finite_supports(characters):
    """A support yields a finite diagonal stabilizer iff its character rank is two."""
    result = {}
    for mark in product(range(3), repeat=2):
        if mark == (0, 0):
            continue
        support = tuple(
            i for i, (a,b) in enumerate(characters) if (a*mark[0]+b*mark[1]) % 3 == 0
        )
        if sp.Matrix([characters[i] for i in support]).rank() == 2:
            result[mark] = support
    return result


def tangent(rel, g):
    prime = 97
    elem = sp.Matrix(16,6,lambda i,j: int(sp.numer(rel[i,j]))
                     * pow(int(sp.denom(rel[i,j]))*g[i%4], -1, prime) % prime)
    return theta_ranks(elem.to_DM().convert_to(sp.GF(prime)))


def exact_tangent(rel, weights, expected):
    from moduli_tangent import build_tangent_data

    omega = (-1 + sp.sqrt(-3))/2
    field = sp.QQ.algebraic_field(omega)
    mark = sp.diag(*(sp.expand_complex(omega**(k%3)) for k in weights))
    relation = sp.kronecker_product(sp.eye(4), mark.inv()) * rel
    matrices = build_tangent_data(relation, coefficient_domain=field)
    assert tuple(matrices[k].to_DM().convert_to(field).rank() for k in ("mu","theta","orbit")) == expected


def main(exact=False):
    rank_one = [(1,1),(1,2),(0,2),(-1,2),(2,1),(2,0),(2,-1)]
    rank_two = [(2,0),(1,1),(0,2),(2,-1),(1,-1),(-1,2),(-1,1)]
    assert finite_supports(rank_one) == {
        (1,1):(1,4), (2,2):(1,4), (1,2):(0,3,6), (2,1):(0,3,6)
    }
    assert finite_supports(rank_two) == {(1,2):(1,3,5), (2,1):(1,3,5)}

    a,b,c,d = Y
    isolated = sp.Matrix.hstack(K[0],K[1],K[2]+K[3],
                                *map(tensor_quad,(c*d+a*a,b*d-a*a,b*c)))
    for omega in (35,61):
        assert (omega**2+omega+1)%97 == 0
        assert tangent(isolated, (omega, 1, 1, omega**2%97)) == (44,45)

    if exact:
        exact_tangent(isolated, (1,0,0,2), (44,45,15))

    X,Yvar = sp.symbols("X Y")
    for m in range(3):
        support = [(i,j) for j in range(3) for i in range(5) if (i+j)%3 == m]
        assert len(support) == 5
        weights = [(i-support[0][0], j-support[0][1]) for i,j in support[1:]]
        assert gcd(*(a*d-b*c for (a,b),(c,d) in combinations(weights,2))) == 3
        sample = dict(zip(support,(1,2,5,7,11)))
        columns = [[sample.get((i,j),0) for i in range(5)] for j in range(3)]
        assert sp.Matrix(columns).rank() == 3
        matrices = [sp.Matrix([[f,h],[h,g]]) for f,h,g in zip(*columns)]
        rel = sp.Matrix.hstack(K[0],K[5],K[2]-K[3],*map(tensor_quad,quadrics(matrices)))
        contraction = third_catalecticant(matrices)
        assert contraction.rank() == 4
        left = sp.Matrix.hstack(*contraction.T.nullspace()).T
        pencil = sp.Matrix(2,3,lambda i,j: left[i,2*j]*X+left[i,2*j+1]*Yvar)
        minors = pencil[0,:].cross(pencil[1,:])
        assert sp.Poly(sp.gcd_list(list(minors)),X,Yvar).total_degree() == 0
        # A constant-rank two pencil with rank-four contraction satisfies the
        # exact all-degree theorem of CY_RANKTHREE_ELLIPTIC_KOSZUL, all conic types.
        for omega in (35,61):
            g = tuple(pow(omega, (weight-m-1)%3,97) for weight in (0,1,1,2))
            assert tangent(rel,g) == (44,43)
        if exact:
            exact_tangent(rel, tuple(k-m-1 for k in (0,1,1,2)), (44,43,15))
    print("PASS: all low-rank markings, three regular biforms, five smooth dimensions over both residues")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="Audit the full tangents independently over Q(omega)")
    main(parser.parse_args().exact)
