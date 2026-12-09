"""Exact degree-three component certificates for the Q and V families.

Run from the repository root:
    python3 code/verify_moduli_qv.py

Dependency: SymPy (tested with 1.14.0); python-flint accelerates exact arithmetic
when available.  The only imported project input is ``rules`` from verify_qv.
No existing certificate is written or overwritten.  The JSON report goes to
standard output and contains reproducible row/column choices for rank minors.

Scope.  At h=2, this verifies tangent dimensions for the necessary degree-three
determinantal scheme X_3 in Gr(6,16), not a finite AS-regularity criterion.
The universal map (V tensor R) + (R tensor V) has size 64 by 48; its required
rank is 44.  Its four-dimensional kernel gives 80 linear conditions on the
60-dimensional Grassmann tangent space Hom(R,A_2).  Rank 45 gives tangent
dimension 15.  Orbit derivatives have rank 14, and adding the parameter
derivative gives rank 15.  Together with the independently proved AS
regularity of the full Q/V families, this certifies their saturated closures
as components by the local-dimension/tangent-dimension criterion.

The normal forms used here are determined by the existing PBW rewrite rules.
We check all four degree-three overlaps at the selected parameter, plus
NF_3 M = 0 and rank M = 44.  The all-parameter PBW/AS-regularity proof is a
separate input; this finite calculation does not certify it again.  None of
these statements is a formal-proof-assistant verification or a novelty claim.
"""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import json

import sympy as sp

from verify_qv import rules


WORDS2 = list(product(range(4), repeat=2))
WORDS3 = list(product(range(4), repeat=3))
W2 = {word: i for i, word in enumerate(WORDS2)}
W3 = {word: i for i, word in enumerate(WORDS3)}
NORMAL2 = list(combinations_with_replacement(range(4), 2))
NORMAL3 = list(combinations_with_replacement(range(4), 3))


def independent_minor(matrix):
    """Return exact rank and one nonzero maximal minor, with zero-based indices."""
    columns = list(matrix.rref()[1])
    rows = list(matrix[:, columns].T.rref()[1])
    assert len(rows) == len(columns)
    minor = matrix.extract(rows, columns)
    determinant = minor.det(method="domain-ge")
    assert determinant != 0
    return {
        "rank": len(columns),
        "rows_zero_based": rows,
        "columns_zero_based": columns,
        "determinant": str(determinant),
    }


def verify_family(family, parameter=sp.Rational(2)):
    rewrite = rules(family, parameter)
    leading = list(rewrite)
    assert len(leading) == 6

    @lru_cache(None)
    def nf(word):
        for slot in range(len(word) - 1):
            pair = word[slot:slot + 2]
            if pair not in rewrite:
                continue
            result = {}
            for replacement, coefficient in rewrite[pair].items():
                changed = word[:slot] + replacement + word[slot + 2:]
                for normal, scalar in nf(changed).items():
                    result[normal] = result.get(normal, 0) + coefficient * scalar
            return {normal: sp.Rational(scalar) for normal, scalar in result.items() if scalar}
        return {word: sp.Integer(1)}

    def normal_vector(polynomial, basis):
        index = {word: i for i, word in enumerate(basis)}
        result = sp.zeros(len(basis), 1)
        for word, coefficient in polynomial.items():
            for normal, scalar in nf(word).items():
                result[index[normal]] += coefficient * scalar
        return result

    # Both one-step reductions agree for all ambiguous descending triples.
    overlap_words = []
    for triple in combinations(range(4), 3):
        a, b, c = reversed(triple)
        left = {word + (c,): coefficient for word, coefficient in rewrite[a, b].items()}
        right = {(a,) + word: coefficient for word, coefficient in rewrite[b, c].items()}
        assert normal_vector(left, NORMAL3) == normal_vector(right, NORMAL3)
        overlap_words.append("".join(str(i + 1) for i in (a, b, c)))

    relation_polynomials = []
    relation_matrix = sp.zeros(16, 6)
    for j, bad in enumerate(leading):
        polynomial = {bad: sp.Integer(1)}
        polynomial.update({word: -sp.Rational(coefficient) for word, coefficient in rewrite[bad].items()})
        relation_polynomials.append(polynomial)
        for word, coefficient in polynomial.items():
            relation_matrix[W2[word], j] = coefficient
    assert relation_matrix.rank() == 6

    mu = sp.zeros(64, 48)
    for a in range(4):
        for j, polynomial in enumerate(relation_polynomials):
            for word, coefficient in polynomial.items():
                mu[W3[(a,) + word], 6 * a + j] = coefficient
                mu[W3[word + (a,)], 24 + 4 * j + a] = coefficient
    nf3 = sp.Matrix.hstack(*(normal_vector({word: 1}, NORMAL3) for word in WORDS3))
    assert nf3 * mu == sp.zeros(20, 48)
    assert nf3.rank() == 20
    mu_minor = independent_minor(mu)
    assert mu_minor["rank"] == 44
    syzygies = sp.Matrix.hstack(*mu.nullspace())
    assert syzygies.shape == (48, 4)
    assert mu * syzygies == sp.zeros(64, 4)

    # Grassmann chart: each relation varies by one of ten ordered quadratic
    # words.  The kernel coordinates already contain the sign between the
    # two copies of the overlap, so mu' times a syzygy is a sum here.
    theta = sp.zeros(80, 60)
    for j in range(6):
        for m, quadratic in enumerate(NORMAL2):
            for t in range(4):
                value = sp.zeros(20, 1)
                for a in range(4):
                    value += syzygies[6 * a + j, t] * nf3[:, W3[(a,) + quadratic]]
                    value += syzygies[24 + 4 * j + a, t] * nf3[:, W3[quadratic + (a,)]]
                theta[20 * t:20 * (t + 1), 10 * j + m] = value
    theta_minor = independent_minor(theta)
    assert theta_minor["rank"] == 45

    # Diagonal automorphisms diag(u,u,v,v) give a useful small-block check.
    # In total degree zero only the difference in U={x1,x2} degree matters.
    # Each nullspace basis vector is homogeneous because mu preserves this
    # bidegree.  The displayed local minor indices refer to each weight block.
    u_degree = lambda word: sum(i < 2 for i in word)
    source_weights = [u_degree((a,) + leading[j]) for a in range(4) for j in range(6)]
    source_weights += [u_degree(leading[j] + (a,)) for j in range(6) for a in range(4)]
    syzygy_weights = []
    for t in range(4):
        weights = {source_weights[row] for row in range(48) if syzygies[row, t]}
        assert len(weights) == 1
        syzygy_weights.append(weights.pop())
    column_weights = [u_degree(normal) - u_degree(bad) for bad in leading for normal in NORMAL2]
    row_weights = [u_degree(normal) - weight for weight in syzygy_weights for normal in NORMAL3]
    assert all(theta[row, column] == 0
               for row in range(80) for column in range(60)
               if row_weights[row] != column_weights[column])
    weight_blocks = {}
    expected = {-2: (8, 3, 3), -1: (20, 16, 12), 0: (24, 22, 15),
                1: (20, 16, 12), 2: (8, 3, 3)}
    for weight in range(-2, 3):
        block_rows = [row for row in range(80) if row_weights[row] == weight]
        block_columns = [column for column in range(60) if column_weights[column] == weight]
        block = theta.extract(block_rows, block_columns)
        block_minor = independent_minor(block)
        assert (block.rows, block.cols, block_minor["rank"]) == expected[weight]
        weight_blocks[str(weight)] = {"shape": list(block.shape), "rank_minor": block_minor}
    assert sum(block["rank_minor"]["rank"] for block in weight_blocks.values()) == 45

    # The derivative of g.R at the identity: (E tensor 1 + 1 tensor E)R,
    # projected to the ten-dimensional quotient A_2.
    orbit = sp.zeros(60, 16)
    for target in range(4):
        for source in range(4):
            for j, polynomial in enumerate(relation_polynomials):
                derivative = {}
                for word, coefficient in polynomial.items():
                    for slot in range(2):
                        if word[slot] != source:
                            continue
                        changed = word[:slot] + (target,) + word[slot + 1:]
                        derivative[changed] = derivative.get(changed, 0) + coefficient
                orbit[10 * j:10 * (j + 1), 4 * target + source] = normal_vector(derivative, NORMAL2)

    h = sp.Symbol("h")
    symbolic_rules = rules(family, h)
    parameter_derivative = sp.zeros(60, 1)
    for j, bad in enumerate(leading):
        derivative = {word: -sp.diff(sp.sympify(coefficient), h).subs(h, parameter)
                      for word, coefficient in symbolic_rules[bad].items()}
        parameter_derivative[10 * j:10 * (j + 1), 0] = normal_vector(derivative, NORMAL2)
    assert theta * orbit == sp.zeros(80, 16)
    assert theta * parameter_derivative == sp.zeros(80, 1)
    orbit_minor = independent_minor(orbit)
    saturated_minor = independent_minor(orbit.row_join(parameter_derivative))
    assert orbit_minor["rank"] == 14
    assert saturated_minor["rank"] == 15
    assert 60 - theta_minor["rank"] == saturated_minor["rank"]

    return {
        "parameter": str(parameter),
        "relation_order": ["".join(str(i + 1) for i in word) for word in leading],
        "overlaps_checked": overlap_words,
        "degree3_map_shape": list(mu.shape),
        "degree3_rank_minor": mu_minor,
        "degree3_kernel_dimension": syzygies.cols,
        "tangent_constraint_shape": list(theta.shape),
        "tangent_rank_minor": theta_minor,
        "U_degree_weight_blocks": weight_blocks,
        "tangent_dimension": 60 - theta_minor["rank"],
        "orbit_rank_minor": orbit_minor,
        "parameter_derivative_mod_orbit_dimension": saturated_minor["rank"] - orbit_minor["rank"],
        "saturated_family_rank_minor": saturated_minor,
        "status": "PASS",
    }


def main():
    report = {
        "coefficient_field": "QQ",
        "parameter": "2",
        "scope": "Local degree-three determinantal and family tangent certificates only",
        "families": {family: verify_family(family) for family in ("Q", "V")},
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
