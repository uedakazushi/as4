#!/usr/bin/env python3
"""Exact certificates for ordinary twists of quantum polynomial AS4 algebras.

All six displayed coefficient families have independent all-parameter AS
inputs: five are explicit ordinary automorphism twists of quantum polynomial
algebras; the sixth is a cyclic Ore extension of a 3-dimensional Sklyanin
algebra on its smooth Hesse open set. Finite ranks do not prove AS regularity.

Three 16-dimensional ambient components and one 17-dimensional ambient
component are certified. The three-cycle and four-cycle 16-dimensional
images are components only of the closure of the quantum-twist locus;
the former lies in the displayed 17-dimensional cyclic Ore component,
and the latter lies in the existing S-infinity component.
Completeness of the six-image decomposition, dimensions, and generic
nonisomorphism use the separate proofs in papers/as4-moduli.tex.

Only SymPy and the shared exact tangent kernel are used. No files, external
assets, floating-point numbers, or previously generated certificates are read.
"""

from itertools import combinations, product
import json

import sympy as sp

from moduli_tangent import (
    build_tangent_data,
    certificate_report,
    relation_matrix,
)


PAIRS = tuple(combinations(range(4), 2))
A, B, C, p, q, lam = sp.symbols("A B C p q lam", nonzero=True)

FIXED_MINORS = {
    "transposition_minus": ("216", "-4337063500000000/2187", "-9600", "-1", "9600"),
    "double_sign_product_plus": ("-6", "-949614257812500", "-2304", "1", "2304"),
    "double_sign_product_minus": ("6", "-16764930999755859375/2", "11520", "1", "-11520"),
    "three_cycle_image": ("396718580736", "-843716930875/589824", "-2160704/9", "1/3", "1080352/9"),
    "four_cycle_image": ("4096", "-307546875/8388608", "-552960", "-1", "1105920"),
    "cyclic_sklyanin_ore": ("14653564453125000000", "-126138083871470504800113/634493600000", "-12002256", "-1/5", "-18003384/5"),
}


def permutation_matrix(permutation):
    matrix = sp.zeros(4)
    for j, image in enumerate(permutation):
        matrix[image, j] = 1
    return matrix


def quantum_relation(values):
    return relation_matrix([
        {(i, j): 1, (j, i): -value}
        for (i, j), value in zip(PAIRS, values)
    ])


def twisted_quantum(values, permutation):
    relation = quantum_relation(values)
    H = permutation_matrix(permutation)
    same_plane(sp.kronecker_product(H, H) * relation, relation)
    return sp.kronecker_product(sp.eye(4), H.inv()) * relation


def same_plane(source, target):
    """An exact symbolic inclusion witness between two full six-plane bases."""
    pivots = list(target.T.rref()[1])
    assert len(pivots) == 6
    witness = target[pivots, :].inv() * source[pivots, :]
    assert all(sp.simplify(x) == 0 for x in source - target * witness)
    assert sp.simplify(witness.det()) != 0


def transposition_relation(a=A, b=B, c=C):
    return relation_matrix([
        {(0, 0): 1, (1, 1): 1},
        {(0, 2): 1, (2, 1): -a},
        {(1, 2): 1, (2, 0): -a},
        {(0, 3): 1, (3, 1): -b},
        {(1, 3): 1, (3, 0): -b},
        {(2, 3): 1, (3, 2): -c},
    ])


def double_transposition_relation(epsilon, eta, a=A, b=B):
    return relation_matrix([
        {(0, 0): 1, (1, 1): -epsilon},
        {(2, 2): 1, (3, 3): -eta},
        {(0, 3): 1, (2, 1): -a},
        {(0, 2): 1, (3, 1): -b},
        {(1, 3): 1, (2, 0): -b},
        {(1, 2): 1, (3, 0): -a},
    ])


def cyclic_ore_relation(first=p, second=q, scale=lam):
    relations = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        relations.append({(i, i): 1, (j, k): first, (k, j): second})
    for i in range(3):
        relations.append({(3, i): 1, ((i + 1) % 3, 3): -scale})
    return relation_matrix(relations)


def three_cycle_relation(a=A, scale=lam):
    return cyclic_ore_relation(-a, 0, scale)


def four_cycle_relation(epsilon=1, a=A):
    relations = [
        {(i, i): 1, ((i + 1) % 4, (i - 1) % 4): -a}
        for i in range(4)
    ]
    relations += [
        {(0, 1): 1, (2, 3): -epsilon},
        {(1, 2): 1, (3, 0): -epsilon},
    ]
    return relation_matrix(relations)


def symbolic_twists_and_identifications():
    """Exact identities on the full coefficient tori, including both signs."""
    same_plane(twisted_quantum([-1, A, B, A, B, C], (1, 0, 2, 3)),
               transposition_relation())
    # BILN v1 Table 11, Ore extension Type S2, with
    # (alpha,a,d,p_lit)=(A,-C/B,1/C,-1).
    literature_s2 = relation_matrix([
        {(2, 0): 1, (0, 2): 1/A},
        {(2, 1): 1, (1, 2): -1/A},
        {(0, 0): 1, (1, 1): -1},
        {(3, 0): 1, (0, 3): 1/B},
        {(3, 1): 1, (1, 3): -1/B},
        {(3, 2): 1, (2, 3): -1/C},
    ])
    generators = sp.Matrix([[sp.I, 1, 0, 0], [-sp.I, 1, 0, 0],
                            [0, 0, 1, 0], [0, 0, 0, 1]])
    same_plane(sp.kronecker_product(generators, generators) * literature_s2,
               transposition_relation())
    for epsilon, eta in product((1, -1), repeat=2):
        relation = double_transposition_relation(epsilon, eta)
        same_plane(twisted_quantum([epsilon, A, B, B, A, eta], (1, 0, 3, 2)),
                   relation)
        D = sp.diag(1, sp.I, 1, sp.I)
        same_plane(sp.kronecker_product(D, D) * relation,
                   double_transposition_relation(-epsilon, -eta, A, -B))
        # These generators give the entire centralizer of (01)(23) in S4.
        swap = permutation_matrix((1, 0, 2, 3))
        same_plane(sp.kronecker_product(swap, swap) * relation,
                   double_transposition_relation(epsilon, eta, B, A))
        swap = permutation_matrix((0, 1, 3, 2))
        same_plane(sp.kronecker_product(swap, swap) * relation,
                   double_transposition_relation(epsilon, eta, B, A))
        interchange = permutation_matrix((2, 3, 0, 1))
        same_plane(sp.kronecker_product(interchange, interchange) * relation,
                   double_transposition_relation(eta, epsilon, 1 / A, 1 / B))

    same_plane(twisted_quantum([A, 1/A, 1/lam, A, 1/lam, 1/lam], (1, 2, 0, 3)),
               three_cycle_relation())
    for epsilon in (1, -1):
        same_plane(twisted_quantum([A, epsilon, 1/A, A, epsilon, A], (1, 2, 3, 0)),
                   four_cycle_relation(epsilon))
        zeta = (1 + sp.I) / sp.sqrt(2)
        D = sp.diag(1, zeta, 1, -zeta)
        same_plane(sp.kronecker_product(D, D) * four_cycle_relation(epsilon),
                   four_cycle_relation(-epsilon, -sp.I * A))

    # K cyclically permutes the three Sklyanin relations, so lambda K is a
    # graded automorphism of that AS3 algebra for every allowed coefficient.
    K = permutation_matrix((1, 2, 0, 3))
    relation = cyclic_ore_relation()
    assert sp.kronecker_product(K, K) * relation[:, :3] == relation[:, [1, 2, 0]]
    return {"all_parameter_quantum_twist_identities": True,
            "transposition_identified_with_ore_type_S2_p_minus": True,
            "double_simultaneous_sign_flip": True,
            "double_centralizer_generators": True,
            "four_cycle_sign_flip": True,
            "cyclic_sklyanin_automorphism": True}


def double_sign_obstruction():
    """Polynomial certificate that a diagonal isomorphism preserves eps*eta.

Once the reduced six-line point scheme and its vertex permutation have
forced a monomial isomorphism, the preceding centralizer identities remove
its permutation. F0,F1,E0,E1 below are four necessary coefficient equations.
The identity produces a nonzero monomial if the two sign products differ.
The geometric reduction to monomial maps is proved separately in the paper.
"""
    d0, d1, d2, d3, ap = sp.symbols("d0 d1 d2 d3 ap", nonzero=True)
    count = 0
    for e, h, ep, hp in product((1, -1), repeat=4):
        if e * h == ep * hp:
            continue
        F0 = ep * d0**2 - e * d1**2
        F1 = hp * d2**2 - h * d3**2
        E0 = ap * d0 * d3 - A * d1 * d2
        E1 = ap * d1 * d2 - A * d0 * d3
        delta = e * ep - h * hp
        assert delta in (2, -2)
        identity = d0*d3*E1 - d1*d2*E0 + A*e*F0*d2**2 - A*h*F1*d0**2
        assert sp.expand(identity - A*delta*d0**2*d2**2) == 0
        count += 1
    assert count == 8
    return {"opposite_sign_product_cases": count,
            "nonzero_monomial_obstruction": "A*(epsilon*epsilon_prime-eta*eta_prime)*d0^2*d2^2"}


def four_cycle_infinity_boundary():
    """C4,+ (s^2) is S-infinity(s^-4,-1,1), for every nonzero s."""
    s = sp.Symbol("s", nonzero=True)
    alpha = s**-4
    target = relation_matrix([
        {(0, 1): 1, (1, 0): -1, (2, 3): -alpha, (3, 2): -alpha},
        {(0, 1): 1, (1, 0): 1, (2, 3): -1, (3, 2): 1},
        {(0, 2): 1, (2, 0): -1, (3, 1): 1, (1, 3): 1},
        {(0, 2): 1, (2, 0): 1, (3, 1): -1, (1, 3): 1},
        {(0, 0): -1, (1, 1): 1, (2, 2): 1, (3, 3): 1},
        {(1, 1): 1, (2, 2): (1 + alpha)/2, (3, 3): (1 - alpha)/2},
    ])
    M = sp.Matrix([[1, 1, 0, 0], [0, 0, 1, 1],
                   [1, -1, 0, 0], [0, 0, -1, 1]]) / 2
    D = sp.diag(1, sp.I, sp.I/s, 1/s)
    transform = D * M.T
    assert sp.simplify(transform.det() + 1/(4*s**2)) == 0
    same_plane(sp.kronecker_product(transform, transform) * four_cycle_relation(1, s**2),
               target)
    # The coefficient curve is in the closure of the standard Sklyanin
    # surface, and the S-infinity formulas have regular denominators there.
    t = sp.Symbol("t")
    beta = -1 + t
    gamma = -(alpha + beta)/(1 + alpha*beta)
    assert sp.cancel(alpha + beta + gamma + alpha*beta*gamma) == 0
    assert sp.simplify(gamma.subs(t, 0) - 1) == 0
    return {"parameters": ["s^-4", "-1", "1"],
            "change_of_generators_determinant": "-1/(4*s^2)",
            "relation_planes_equal": True,
            "sklyanin_surface_boundary_identity": True}


def point_open_check(values):
    values = dict(zip(PAIRS, map(sp.sympify, values)))
    triples = []
    for i, j, k in combinations(range(4), 3):
        value = sp.simplify(values[i, j] * values[j, k] / values[i, k] - 1)
        assert value != 0
        triples.append(str(value))
    return triples


def main():
    identities = symbolic_twists_and_identifications()
    obstruction = double_sign_obstruction()
    infinity_boundary = four_cycle_infinity_boundary()
    cases = [
        ("transposition_minus", transposition_relation(), [A, B, C],
         {A: 2, B: 3, C: 5}, (44, 13, 3, 16), True),
        ("double_sign_product_plus", double_transposition_relation(1, 1), [A, B],
         {A: 2, B: 3}, (44, 14, 2, 16), True),
        ("double_sign_product_minus", double_transposition_relation(1, -1), [A, B],
         {A: 2, B: 3}, (44, 14, 2, 16), True),
        ("three_cycle_image", three_cycle_relation(), [A, lam],
         {A: 2, lam: 3}, (43, 14, 2, 16), False),
        ("four_cycle_image", four_cycle_relation(), [A],
         {A: 2}, (43, 15, 1, 16), False),
        ("cyclic_sklyanin_ore", cyclic_ore_relation(), [p, q, lam],
         {p: 2, q: 3, lam: 5}, (43, 14, 3, 17), True),
    ]
    reports = {}
    for name, relation, parameters, point, expected, ambient in cases:
        data = build_tangent_data(relation.subs(point),
                                  [relation.diff(v).subs(point) for v in parameters])
        report = certificate_report(data)
        ranks = tuple(report[key]["rank"] for key in (
            "tangent_rank_minor", "orbit_rank_minor", "parameter_rank_minor",
            "saturated_family_rank_minor"))
        assert ranks == expected, (name, ranks, expected)
        assert report["degree3_rank_minor"]["rank"] == 44
        minors = tuple(report[key]["determinant"] for key in (
            "degree3_rank_minor", "tangent_rank_minor", "orbit_rank_minor",
            "parameter_rank_minor", "saturated_family_rank_minor"))
        assert minors == FIXED_MINORS[name]
        if ambient:
            assert report["tangent_dimension"] == expected[-1]
        report.update({"point": {str(k): str(v) for k, v in point.items()},
                       "ambient_component_certificate": ambient})
        reports[name] = report
    # These strict inequalities give the reduced union of six coordinate
    # lines as the first point set; the argument is in the accompanying proof.
    point_opens = {
        "transposition": point_open_check([-1, 2, 3, 2, 3, 5]),
        "double_plus": point_open_check([1, 2, 3, 3, 2, 1]),
        "double_minus": point_open_check([1, 2, 3, 3, 2, -1]),
        "three_cycle": point_open_check([2, sp.Rational(1, 2), sp.Rational(1, 3),
                                          2, sp.Rational(1, 3), sp.Rational(1, 3)]),
        "four_cycle": point_open_check([2, 1, sp.Rational(1, 2), 2, 1, 2]),
    }
    delta = (1 + 2**3 + 3**3)**3 - 27*2**3*3**3
    assert delta == 40824
    print(json.dumps({"status": "PASS", "symbolic_identities": identities,
                      "double_sign_obstruction": obstruction,
                      "four_cycle_infinity_boundary": infinity_boundary,
                      "point_scheme_open_values": point_opens,
                      "sklyanin_ore_hesse_discriminant": delta,
                      "certificates": reports,
                      "new_ambient_components_certified": 4,
                      "quantum_twist_closure_components_proved_in_paper": 6,
                      "all_AS4_components_determined": False,
                      "formal_proof_checked": False}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
