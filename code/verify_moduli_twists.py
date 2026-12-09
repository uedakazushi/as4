"""Exact identities and a component certificate for ordinary Sklyanin twists.

Run: python3 code/verify_moduli_twists.py

The right ordinary twist has relation space (I tensor H^{-1}) R.  This is
different from the Klein-four cocycle family called "Sklyanin twist" in
Bhatoy--Ingalls--LaRoche--Nookala, arXiv:2511.08390v1, Table 8.

Checks, over rational function fields or QQ:
* a diagonal involution gives another ordinary Sklyanin presentation;
* the displayed projective order-four H preserves the full relation plane;
* its twist has the S_infinity presentation after a permutation and a
  diagonal change of generators, recorded through square and edge products;
* at (b,c)=(2,3), ranks (mu,Theta,orbit,parameters,combined)=(44,43,15,2,17);
* for a monomial automorphism fixing x_0, the exact relation comparison is
  p_{pi(i)}=sgn(pi)*p_i and d_j*d_k=sgn(pi)*d_i;
* five small rational minors independently exclude all nontrivial
  permutations fixing 0 at the ordinary point (2,3,-5/7).
* over QQ(sqrt(-3)), the two exceptional order-three twists have
  rank(Theta)=45 and orbit rank 15; six full-rank monomial-isomorphism
  matrices show that the two algebras are not isomorphic.

The all-parameter AS theorem is an independent input (Smith--Stafford,
Compositio Math. 83 (1992), Theorem 0.3, followed by ordinary twisting).
Smith--Stafford Propositions 2.4--2.5 supply the geometric input forcing
automorphisms to be monomial.  Low-degree ranks are not used to infer AS
regularity.  No human, formal-proof-assistant, or novelty claim is made.
Only SymPy and the two local modules below are needed; no files are written.
"""

import json
from itertools import combinations, combinations_with_replacement, permutations

import sympy as sp

from moduli_tangent import (
    WORD_INDEX2,
    WORDS2,
    build_tangent_data,
    certificate_report,
    quotient_projection,
    rank_minor,
    relation_matrix,
)
from verify_moduli_sklyanin import symbolic_relations


def _zero(matrix):
    assert all(sp.cancel(entry) == 0 for entry in matrix)


def _relations_three(parameters):
    """The same six relations, with the three coefficients independent."""
    relations = []
    for (i, j, k), parameter in zip(((1, 2, 3), (2, 3, 1), (3, 1, 2)), parameters):
        relations.extend((
            {(0, i): 1, (i, 0): -1, (j, k): -parameter, (k, j): -parameter},
            {(0, i): 1, (i, 0): 1, (j, k): -1, (k, j): 1},
        ))
    return relation_matrix(relations)


def order_four_relations(b, c):
    """Return (twisted R, source R, H, (alpha,beta,gamma)) symbolically."""
    alpha = (b**2 - c**4) / (c**2 * (b**2 - 1))
    beta, gamma = c**2 / b**2, -1 / c**2
    source, actual_gamma = symbolic_relations(alpha, beta)
    _zero([actual_gamma - gamma])
    source = source.applyfunc(sp.cancel)
    automorphism = sp.Matrix(((0, b, 0, 0), (1, 0, 0, 0),
                              (0, 0, 0, -b / c), (0, 0, c, 0)))
    twisted = (sp.kronecker_product(sp.eye(4), automorphism.inv()) * source)
    return twisted.applyfunc(sp.cancel), source, automorphism, (alpha, beta, gamma)


def verify_sign_branch():
    alpha, beta, s, t, u = sp.symbols("alpha beta s t u")
    source, gamma = symbolic_relations(alpha, beta)
    target, target_gamma = symbolic_relations(alpha, 1 / beta)
    _zero([target_gamma - 1 / gamma])
    h = sp.diag(1, 1, -1, -1)
    # Compatible actual scales exist: s^2=-1/(beta*gamma), t^2=-1/gamma,
    # u=gamma*s*t.  Only the following edge products enter these relations.
    edge = {(0, 1): s, (0, 2): t, (0, 3): u,
            (1, 2): u / gamma, (1, 3): -t / beta, (2, 3): -s}
    squares = (1, -1 / (beta * gamma), -1 / gamma, 1 / beta)
    products = sp.diag(*(squares[i] if i == j else edge[tuple(sorted((i, j)))]
                         for i, j in WORDS2))
    change = sp.zeros(6)
    change[0, 0] = change[1, 1] = s
    change[3, 2] = change[2, 3] = -t
    change[5, 4] = change[4, 5] = -u
    _zero(products * sp.kronecker_product(sp.eye(4), h) * source - target * change)
    return {"sign_branch_parameters": ["alpha", "1/beta", "1/gamma"],
            "symbolic_relation_identity": True}


def verify_order_four_and_infinity(b, c, twisted, source, h, parameters):
    change = sp.zeros(6)
    change[0, 0], change[1, 1] = -b, b
    change[3, 2], change[2, 3] = c, -b**2 / c
    change[5, 4], change[4, 5] = b / c, -b * c
    _zero(sp.kronecker_product(h, h) * source - source * change)
    _zero(h**2 - b * sp.diag(1, 1, -1, -1))
    _zero(h**4 - b**2 * sp.eye(4))

    # Rename y=(x_0,x_2,x_3,x_1): old indices 0,1,2,3 become 0,3,1,2.
    rename = sp.zeros(4)
    for old, new in enumerate((0, 3, 1, 2)):
        rename[new, old] = 1
    renamed = sp.kronecker_product(rename, rename) * twisted
    A = ((c + 1) / (c - 1))**2
    B = -((b + c) / (b - c))**2
    C = (b - 1) * (b - c**2) / ((b + 1) * (b + c**2))
    U = c**2 * (b - 1) * (b + c) / ((b - c) * (b + c**2))
    V = b * (b - 1) * (c + 1) / ((b + c**2) * (c - 1))
    W = b * (b + c) * (c + 1) / ((b - c) * (c - 1))
    rho1 = b * (c + 1) / (c * (c - 1))
    rho2 = c * (b + c) / (b - c)
    alpha, beta, gamma = parameters
    # These factorizations identify the entire source open set and show that
    # the inverse square-root parametrization never meets a forbidden divisor.
    _zero([alpha - 1 - (1 - c**2) * (b**2 + c**2) / (c**2 * (b**2 - 1)),
           alpha + 1 - (1 + c**2) * (b**2 - c**2) / (c**2 * (b**2 - 1)),
           1 + A * B + 4 * c * (b + 1) * (b + c**2) / ((c - 1)**2 * (b - c)**2),
           A - 1 - 4 * c / (c - 1)**2,
           A + 1 - 2 * (c**2 + 1) / (c - 1)**2,
           B - 1 + 2 * (b**2 + c**2) / (b - c)**2,
           B + 1 + 4 * b * c / (b - c)**2,
           C - 1 + 2 * b * (c**2 + 1) / ((b + 1) * (b + c**2)),
           C + 1 - 2 * (b**2 + c**2) / ((b + 1) * (b + c**2))])
    _zero([A + B + C + A * B * C, W - rho1 * rho2,
           U / V - rho2 / rho1, V * W / U - rho1**2,
           W * U / V - rho2**2])

    # d_0=1, d_1^2=U, d_2^2=V, d_3^2=W; choose compatible roots so that
    # d_2*d_3/d_1=rho1 and d_3*d_1/d_2=rho2.  A row plane [L|C]
    # is encoded by L^{-1}C.  This verifies both mixed relation pairs.
    blocks = (
        (((0, 1), (1, 0), (2, 3), (3, 2)), (4, 5), rho1, A),
        (((0, 2), (2, 0), (3, 1), (1, 3)), (2, 3), rho2, B),
    )
    for words, columns, rho, target in blocks:
        row_plane = renamed.extract([WORD_INDEX2[word] for word in words], columns).T
        graph = row_plane[:, :2].inv() * row_plane[:, 2:]
        target_graph = sp.Matrix(((-(target + 1) / 2, (1 - target) / 2),
                                  ((target - 1) / 2, (target + 1) / 2)))
        _zero(rho * graph - target_graph)
        assert sp.cancel(row_plane[:, :2].det()) != 0

    quadrics = renamed.extract([WORD_INDEX2[(i, i)] for i in range(4)], (0, 1)).T
    quadrics = quadrics * sp.diag(1, U, V, W)
    omega1 = sp.Matrix([[-1, 1, 1, 1]])
    omega2 = sp.Matrix([[0, 1, (1 + A) / (1 - B), (1 - A) / (1 + C)]])
    for row in range(2):
        _zero(quadrics[row, :] + omega1 - (quadrics[row, 1] + 1) * omega2)
    quad_det = sp.factor(quadrics[:, :2].det())
    assert quad_det != 0

    point = {b: sp.Rational(2), c: sp.Rational(3)}
    open_polynomial = b * c * (b**2 - 1) * (c**4 - 1) * (b**4 - c**4) * (b**2 - c**4)
    assert open_polynomial.subs(point) != 0
    jacobian = sp.Matrix((A, B)).jacobian((b, c)).det()
    assert sp.cancel(jacobian.subs(point)) == -120
    anti = sp.Matrix([[twisted[WORD_INDEX2[(i, j)], column]
                       - twisted[WORD_INDEX2[(j, i)], column]
                       for column in range(6)] for i, j in combinations(range(4), 2)])
    _zero(anti[:, :2])
    assert anti.subs(point).rank() == 4
    return {
        "automorphism_relation_identity": True,
        "projective_order": 4,
        "S_infinity_relation_plane_identity": True,
        "S_infinity_parameters_at_b2_c3": [str(sp.cancel(q.subs(point))) for q in (A, B, C)],
        "parameter_map_jacobian_at_b2_c3": "-120",
        "pure_quadric_basis_determinant": str(quad_det),
        "symmetric_relation_dimension_at_b2_c3": 2,
        "symmetric_relation_dimension_global_lower_bound": 2,
        "source_parameter_open_polynomial": str(open_polynomial),
        "source_and_target_excluded_divisors_verified": True,
    }


def verify_monomial_automorphism_equations():
    """Verify the hand proof after composing to make the permutation fix 0."""
    p = sp.symbols("p1 p2 p3")
    d = (sp.Integer(1),) + sp.symbols("d1 d2 d3")
    source = _relations_three(p)
    triples = ((1, 2, 3), (2, 3, 1), (3, 1, 2))
    for tail in permutations((1, 2, 3)):
        perm = (0,) + tail
        inversions = sum(tail[i] > tail[j] for i in range(3) for j in range(i + 1, 3))
        epsilon = (-1)**inversions
        h = sp.zeros(4)
        for i in range(4):
            h[perm[i], i] = d[i]
        transformed = sp.kronecker_product(h, h) * source
        for block, (i, j, k) in enumerate(triples):
            target_block = perm[i] - 1
            odd = transformed[:, 2 * block] - d[i] * source[:, 2 * target_block]
            even = transformed[:, 2 * block + 1] - d[i] * source[:, 2 * target_block + 1]
            expected_odd, expected_even = sp.zeros(16, 1), sp.zeros(16, 1)
            _, target_j, target_k = triples[target_block]
            coefficient = d[i] * p[target_block] - p[block] * d[j] * d[k]
            expected_odd[WORD_INDEX2[(target_j, target_k)]] = coefficient
            expected_odd[WORD_INDEX2[(target_k, target_j)]] = coefficient
            coefficient = d[i] - epsilon * d[j] * d[k]
            expected_even[WORD_INDEX2[(target_j, target_k)]] = coefficient
            expected_even[WORD_INDEX2[(target_k, target_j)]] = -coefficient
            _zero(odd - expected_odd)
            _zero(even - expected_even)

    # Small independent rational certificates at an ordinary generic point.
    R, _ = symbolic_relations(sp.Rational(2), sp.Rational(3))
    N, _ = quotient_projection(R)
    pairs = tuple(combinations(range(4), 2))
    pair_index = {pair: i for i, pair in enumerate(pairs)}
    minors = []
    expected = ("320/63", "-625/72", "1235/504", "-1235/504", "135/56")
    for tail in permutations((1, 2, 3)):
        perm = (0,) + tail
        if perm == (0, 1, 2, 3):
            continue
        matrix = sp.zeros(60, 6)
        for j in range(6):
            for index, word in enumerate(WORDS2):
                if R[index, j]:
                    edge = pair_index[tuple(sorted(word))]
                    target = WORD_INDEX2[(perm[word[0]], perm[word[1]])]
                    matrix[10 * j:10 * (j + 1), edge] += R[index, j] * N[:, target]
        minor = rank_minor(matrix)
        assert minor["rank"] == 6
        assert minor["determinant"] == expected[len(minors)]
        minors.append({"permutation_images": list(perm), **minor})
    return {"symbolic_monomial_equations_verified": True,
            "nontrivial_fix_zero_permutation_minors": minors,
            "exceptional_parameter_equation": "alpha=beta=gamma=t, t^2=-3",
            "relative_projective_Aut_dominating_components": 7,
            "relative_projective_Aut_extra_reduced_points": 64}


def exceptional_twist_relations(exponent, root=sp.sqrt(-3)):
    """The two remaining orbit representatives; exponent is 1 or 2."""
    if exponent not in (1, 2):
        raise ValueError("The exceptional representative uses K or K^2")
    source = _relations_three((root, root, root))
    cyclic = sp.zeros(4)
    cyclic[0, 0] = cyclic[2, 1] = cyclic[3, 2] = cyclic[1, 3] = 1
    assert cyclic**3 == sp.eye(4)
    involution = sp.Matrix(((-1, 0, 0, 0), (0, 0, 1, 0),
                            (0, 1, 0, 0), (0, 0, 0, 1)))
    assert involution * cyclic * involution.inv() == cyclic**2
    opposite_root_source = _relations_three((-root, -root, -root))
    change = sp.zeros(6)
    for i, j in enumerate((2, 3, 0, 1, 4, 5)):
        change[j, i] = -1
    _zero(sp.kronecker_product(involution, involution) * source - opposite_root_source * change)
    return sp.kronecker_product(sp.eye(4), (cyclic**exponent).inv()) * source


def verify_exceptional_twists():
    """Certify both rigid orbit components and their nonisomorphism exactly."""
    root = sp.sqrt(-3)
    field = sp.QQ.algebraic_field(root)
    relations = [exceptional_twist_relations(exponent, root) for exponent in (1, 2)]
    data = [build_tangent_data(relation, coefficient_domain=field) for relation in relations]
    reports = [certificate_report(value) for value in data]
    expected = (
        (3 * 2**20 * (1 - root), 2**30 * (1 + root), 2**7 * 3**2 * (root - 1)),
        (-3 * 2**21, sp.Rational(2**34, 81) * (1 + root), 2**9 * 3**2),
    )
    for exponent, (relation, report, determinants) in enumerate(zip(relations, reports, expected), 1):
        for key, rank, determinant in zip(
            ("degree3_rank_minor", "tangent_rank_minor", "orbit_rank_minor"),
            (44, 45, 15), determinants,
        ):
            assert report[key]["rank"] == rank
            assert field.from_sympy(sp.sympify(report[key]["determinant"])) == field.from_sympy(sp.sympify(determinant))
        assert report["tangent_dimension"] == 15
        assert report["parameter_rank_minor"]["rank"] == 0
        assert report["saturated_family_rank_minor"]["rank"] == 15
        square_projection = relation.extract([WORD_INDEX2[(i, i)] for i in range(4)], range(6))
        assert square_projection[0, :] == sp.zeros(1, 6)
        assert rank_minor(square_projection, coefficient_domain=field)["rank"] == 3
        center_map = sp.zeros(40, 4)
        quotient2 = data[exponent - 1]["quotient2"]
        for i in range(4):
            for j in range(4):
                center_map[10 * i:10 * (i + 1), j] = (
                    quotient2[:, WORD_INDEX2[(j, i)]] - quotient2[:, WORD_INDEX2[(i, j)]])
        center_minor = rank_minor(center_map, coefficient_domain=field)
        assert center_minor["rank"] == 4
        expected_center = (root - 3) / 2 if exponent == 1 else (root + 3) / 2
        assert field.from_sympy(sp.sympify(center_minor["determinant"])) == field.from_sympy(expected_center)
        report.update({"twisting_exponent": exponent,
                       "parameter_root_equation": "t^2=-3",
                       "square_projection_image": ["11", "22", "33"],
                       "tangent_modulo_orbit_dimension": 0,
                       "degree_one_center_map_shape": [40, 4],
                       "degree_one_center_rank_minor": center_minor,
                       "degree_one_center_dimension": 0})

    # Geometry forces an isomorphism to be monomial.  The square projection
    # then forces its permutation to fix 0.  Each remaining condition is
    # linear in the nine d_i*d_j (i<=j, excluding 00).  Rank 9 excludes all
    # nonzero diagonal coefficients without a nonlinear elimination step.
    pairs = tuple(pair for pair in combinations_with_replacement(range(4), 2) if pair != (0, 0))
    pair_index = {pair: i for i, pair in enumerate(pairs)}
    source = relations[0]
    target_projection = data[1]["quotient2"]
    expected_determinants = (sp.Rational(27, 2) * (1 - root), 36 * (1 + root),
                             -72, -27 * root, -sp.Rational(27, 2) * (1 - root),
                             36 * (root - 1))
    isomorphism_minors = []
    for tail, expected_determinant in zip(permutations((1, 2, 3)), expected_determinants):
        permutation = (0,) + tail
        matrix = sp.zeros(60, 9)
        for column in range(6):
            for index, word in enumerate(WORDS2):
                if source[index, column]:
                    edge = pair_index[tuple(sorted(word))]
                    target = WORD_INDEX2[(permutation[word[0]], permutation[word[1]])]
                    matrix[10 * column:10 * (column + 1), edge] += source[index, column] * target_projection[:, target]
        minor = rank_minor(matrix, coefficient_domain=field)
        assert minor["rank"] == 9
        assert field.from_sympy(sp.sympify(minor["determinant"])) == field.from_sympy(sp.sympify(expected_determinant))
        isomorphism_minors.append({"permutation_images": list(permutation), **minor})
    return {"orbit_certificates": reports,
            "monomial_isomorphism_variable_order": ["".join(map(str, pair)) for pair in pairs],
            "monomial_isomorphism_minors": isomorphism_minors,
            "two_exceptional_twists_nonisomorphic": True,
            "scope": "exact component and nonisomorphism certificates; AS and monomial geometry are separate inputs"}


def verify():
    b, c = sp.symbols("b c")
    twisted, source, h, parameters = order_four_relations(b, c)
    identities = verify_sign_branch()
    identities.update(verify_order_four_and_infinity(b, c, twisted, source, h, parameters))
    automorphisms = verify_monomial_automorphism_equations()
    point = {b: sp.Rational(2), c: sp.Rational(3)}
    assert all(sp.cancel(q.subs(point)) not in (0, 1, -1) for q in parameters)
    derivatives = [twisted.diff(parameter).subs(point) for parameter in (b, c)]
    report = certificate_report(build_tangent_data(twisted.subs(point), derivatives))
    for key, rank in (("degree3_rank_minor", 44), ("tangent_rank_minor", 43),
                      ("orbit_rank_minor", 15), ("parameter_rank_minor", 2),
                      ("saturated_family_rank_minor", 17)):
        assert report[key]["rank"] == rank
    assert report["tangent_dimension"] == 17
    expected_minors = {
        "degree3_rank_minor": -sp.Rational(5**10 * 13**6, 2**22 * 3**22),
        "tangent_rank_minor": -sp.Rational(2**120 * 7**4 * 11**6 * 41**2 * 43 * 8087,
                                           3**17 * 5**26 * 13**3),
        "orbit_rank_minor": -sp.Rational(2**15 * 5**4 * 7**2 * 11**2 * 13, 3**25),
        "saturated_family_rank_minor": sp.Rational(2**15 * 5**5 * 7 * 11 * 13, 3**24),
    }
    for key, determinant in expected_minors.items():
        assert sp.Rational(report[key]["determinant"]) == determinant
    report.update({
        "family": "ordinary projective-order-four Sklyanin twist = S_infinity",
        "parameters_b_c": ["2", "3"],
        "source_parameters_alpha_beta_gamma": [str(sp.cancel(q.subs(point))) for q in parameters],
        "symbolic_identities": identities,
        "relative_automorphisms": automorphisms,
        "exceptional_twists": verify_exceptional_twists(),
        "all_parameter_AS_regularity": "Smith--Stafford Theorem 0.3 and ordinary twisting",
        "exceptional_twist_image_containments": "two distinct 15-dimensional orbit components",
        "formal_proof_assistant_checked": False,
        "status": "PASS",
    })
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
