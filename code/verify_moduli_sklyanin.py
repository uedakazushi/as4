"""Exact component certificate for the untwisted four-dimensional Sklyanin family.

Run from the repository root:
    python3 code/verify_moduli_sklyanin.py

Primary relations: Smith--Stafford, Compositio Math. 83 (1992), p.260,
Equation (0.2.2), also Bhatoy--Ingalls--LaRoche--Nookala, arXiv:2511.08390v1,
Table 7. The all-parameter AS-regularity/Hilbert theorem is Smith--Stafford,
Theorem 0.3. The family used here is the open set alpha,beta,gamma not in
{0,1,-1}, with gamma=-(alpha+beta)/(1+alpha*beta), 1+alpha*beta nonzero.

At (alpha,beta,gamma)=(2,3,-5/7), this verifies rank(mu)=44,
rank(Theta)=43, orbit rank 15 and combined family rank 17. It does not infer
AS regularity from finite degrees, and it is not the separate Sklyanin twist
family in BILN Table 2. No novelty or formal-verification claim is made.
Requires SymPy and the local moduli_tangent module; writes JSON to stdout.
"""

import json

import sympy as sp

from moduli_tangent import build_tangent_data, certificate_report, relation_matrix


def symbolic_relations(alpha, beta):
    """Return f1,...,f6, using the cyclic triples (1,2,3),(2,3,1),(3,1,2)."""
    gamma = -(alpha + beta) / (1 + alpha * beta)
    relations = []
    for i, j, k, parameter in ((1, 2, 3, alpha), (2, 3, 1, beta), (3, 1, 2, gamma)):
        relations.append({(0, i): 1, (i, 0): -1, (j, k): -parameter, (k, j): -parameter})
        relations.append({(0, i): 1, (i, 0): 1, (j, k): -1, (k, j): 1})
    return relation_matrix(relations), gamma


def verify():
    alpha, beta = sp.symbols("alpha beta")
    symbolic, gamma = symbolic_relations(alpha, beta)
    point = {alpha: sp.Rational(2), beta: sp.Rational(3)}
    gamma_at_point = gamma.subs(point)
    assert 1 + point[alpha] * point[beta] != 0
    assert all(value not in (0, 1, -1) for value in (*point.values(), gamma_at_point))
    assert (alpha + beta + gamma + alpha * beta * gamma).cancel() == 0
    derivatives = [symbolic.diff(parameter).subs(point) for parameter in (alpha, beta)]
    data = build_tangent_data(symbolic.subs(point), derivatives)
    report = certificate_report(data)
    assert report["degree3_rank_minor"]["rank"] == 44
    assert report["tangent_rank_minor"]["rank"] == 43
    assert report["orbit_rank_minor"]["rank"] == 15
    assert report["parameter_rank_minor"]["rank"] == 2
    assert report["saturated_family_rank_minor"]["rank"] == 17
    assert report["tangent_dimension"] == 17
    # Pin the three main rational minors, not just a rank inferred modulo p.
    assert report["tangent_rank_minor"]["determinant"] == (
        "8160249282398746929266688/6496129024175384521484375")
    assert report["orbit_rank_minor"]["determinant"] == "144000"
    assert report["saturated_family_rank_minor"]["determinant"] == "-12000"
    report.update({
        "family": "untwisted four-dimensional Sklyanin",
        "parameters_alpha_beta_gamma": ["2", "3", str(gamma_at_point)],
        "gamma_derivatives_alpha_beta": [str(gamma.diff(parameter).subs(point))
                                          for parameter in (alpha, beta)],
        "scope": "exact local degree-three and family tangent certificate",
        "all_parameter_AS_regularity": "separate input: Smith--Stafford Theorem 0.3",
        "formal_proof_assistant_checked": False,
        "status": "PASS",
    })
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
