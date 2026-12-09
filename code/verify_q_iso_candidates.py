"""Exact degree-one isomorphism checks for the Q family (SymPy 1.14).

Run this file to regenerate research_inputs/q_isomorphism_certificate.json.
Import it to use relation_residuals, check_map, or the eigenbasis helpers.
No computations or file writes take place on import.

All matrices use column images: M[:,j] is the image of source generator x_j
in target coordinates. A vanishing 10 x 6 residual matrix means all six
source relations vanish in the target degree-two PBW basis. Together with
det(M) != 0, this gives a graded isomorphism: it induces a graded surjection
between algebras with the same Hilbert series. The Hilbert-series premise
is supplied by the existing Q-family PBW proof, not by this degree-two check.

This verifier does not solve the repeated-eigenvalue case h^8 = -1;
see verify_q_isomorphism.py and research/proofs/Q_ISOMORPHISM.tex for that case.
"""

from dataclasses import dataclass
import json
from pathlib import Path

import sympy as sp


ORDERED_WORDS = tuple((i, j) for i in range(4) for j in range(i, 4))
RELATION_WORDS = ((1, 0), (3, 2), (2, 0), (2, 1), (3, 0), (3, 1))


def _parameter(value):
    p = sp.sympify(value)
    if p.is_zero is True:
        raise ValueError("The Q-family parameter must be nonzero.")
    return p


def q_rules(parameter):
    """Bad word -> ordered degree-two expression, using zero-based indices."""
    p = _parameter(parameter)
    return {
        (1, 0): {(0, 1): -1},
        (3, 2): {(2, 3): -1},
        (2, 0): {(0, 3): p},
        (2, 1): {(0, 2): p, (1, 2): p, (0, 3): p},
        (3, 0): {(0, 2): -p},
        (3, 1): {(0, 2): p, (0, 3): -p, (1, 3): p},
    }


def relation_matrix(parameter):
    """16 x 6 matrix, columns = bad word minus its right-hand side."""
    out = sp.zeros(16, 6)
    rules = q_rules(parameter)
    for col, word in enumerate(RELATION_WORDS):
        out[4 * word[0] + word[1], col] = 1
        for normal, coefficient in rules[word].items():
            out[4 * normal[0] + normal[1], col] = -coefficient
    return out


def degree_two_normalizer(parameter):
    """10 x 16 normal-form matrix for the target ordered monomials."""
    out = sp.zeros(10, 16)
    rules = q_rules(parameter)
    for i in range(4):
        for j in range(4):
            for normal, coefficient in rules.get((i, j), {(i, j): 1}).items():
                out[ORDERED_WORDS.index(normal), 4 * i + j] = coefficient
    return out


def nakayama(parameter):
    """nu satisfying (nu tensor id^3) tau(w) = -w, column-image convention."""
    p = _parameter(parameter)
    return sp.Matrix([
        [p**2, 0, 0, 0],
        [0, -p**2, 0, 0],
        [0, 0, 0, -p**-2],
        [0, 0, p**-2, 0],
    ])


def eigenbasis():
    """Columns x1,x2,x3+i*x4,x3-i*x4; independent of parameter."""
    return sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                      [0, 0, 1, 1], [0, 0, sp.I, -sp.I]])


def eigenvalues(parameter):
    p = _parameter(parameter)
    return (p**2, -p**2, -sp.I * p**-2, sp.I * p**-2)


def relation_residuals(matrix, source_parameter, target_parameter):
    """Return the exact residual matrix; callers retain parameter assumptions."""
    m = sp.Matrix(matrix)
    if m.shape != (4, 4):
        raise ValueError("The column-image matrix must have shape (4,4).")
    return (degree_two_normalizer(target_parameter)
            * sp.kronecker_product(m, m)
            * relation_matrix(source_parameter)).applyfunc(sp.factor)


@dataclass(frozen=True)
class MapCheck:
    determinant: sp.Expr
    relation_residuals: sp.Matrix
    nakayama_residuals: sp.Matrix

    @property
    def relations_vanish_identically(self):
        return all(sp.simplify(value) == 0 for value in self.relation_residuals)

    @property
    def determinant_status(self):
        zero = sp.simplify(self.determinant).is_zero
        return "zero" if zero is True else "nonzero" if zero is False else "unresolved"

    @property
    def is_unconditional_isomorphism(self):
        """True only when identities vanish and assumptions establish det != 0."""
        return self.relations_vanish_identically and self.determinant_status == "nonzero"


def check_map(matrix, source_parameter, target_parameter):
    m = sp.Matrix(matrix)
    if m.shape != (4, 4):
        raise ValueError("The column-image matrix must have shape (4,4).")
    return MapCheck(
        determinant=sp.factor(m.det()),
        relation_residuals=relation_residuals(m, source_parameter, target_parameter),
        nakayama_residuals=(nakayama(target_parameter) * m
                           - m * nakayama(source_parameter)).applyfunc(sp.factor),
    )


def serialize_matrix(matrix):
    return [[str(value) for value in matrix.row(i)] for i in range(matrix.rows)]


def nonzero_residuals(matrix):
    return [
        {"word": "".join(str(j + 1) for j in ORDERED_WORDS[i]),
         "relation": "".join(str(j + 1) for j in RELATION_WORDS[j]),
         "coefficient": str(matrix[i, j])}
        for i in range(10) for j in range(6) if matrix[i, j] != 0
    ]


def _remove_nonzero_parameter_factors(expressions, parameter):
    """Only cancel a single power of a parameter assumed nonzero; audit it."""
    result = []
    for expression in expressions:
        if expression == 0:
            continue
        terms = sp.Poly(expression, parameter).terms()
        assert len(terms) == 1, (expression, terms)
        result.append(terms[0][1])
    return list(dict.fromkeys(result))


def main():
    h, k, u, v = sp.symbols("h k u v", nonzero=True)
    a, b, c, d, z, t = sp.symbols("a b c d z T")
    report = {
        "status": "PASS",
        "scope": "Q degree-two map checker and four final branches; exceptional reduction is checked separately by verify_q_isomorphism.py",
        "coefficient_domain": "Q(i)[h,h^-1] with indicated nonzero parameters",
        "proof_status": "internally reviewed; full proof and audit recorded in research/",
        "convention": "nu, not nu^-1; column images; (nu tensor id^3) tau(w)=-w",
        "row_words": ["".join(str(j+1) for j in w) for w in ORDERED_WORDS],
        "relation_words": ["".join(str(j+1) for j in w) for w in RELATION_WORDS],
    }
    char_h = nakayama(h).charpoly(t).as_expr()
    char_k = nakayama(k).charpoly(t).as_expr()
    char_difference = sp.factor(sp.Poly(char_h-char_k, t).coeff_monomial(t**2))
    expected = (k**4-h**4) * (1+h**4*k**4) / (h**4*k**4)
    assert sp.simplify(char_difference-expected) == 0
    assert sp.simplify(char_h-(t**2-h**4)*(t**2+h**-4)) == 0
    basis = eigenbasis()
    assert nakayama(h)*basis == basis*sp.diag(*eigenvalues(h))
    assert degree_two_normalizer(h)*relation_matrix(h) == sp.zeros(10, 6)
    report["characteristic_polynomial"] = str(sp.factor(char_h))
    report["necessary_parameter_equation"] = str(char_difference)
    report["eigenbasis"] = serialize_matrix(basis)
    report["eigenvalues"] = [str(x) for x in eigenvalues(h)]

    involution = sp.Matrix([[-1, 0, 0, 0], [0, 1, 0, 0],
                            [0, 0, 0, sp.I], [0, 0, -sp.I, 0]])
    torus = sp.diag(u, u, v, v)
    assert involution**2 == sp.eye(4)
    assert involution*torus == torus*involution
    for name, matrix in (("identity", sp.eye(4)), ("two_torus", torus),
                         ("involution", involution), ("torus_times_involution", torus*involution)):
        tested = check_map(matrix, h, h)
        assert tested.is_unconditional_isomorphism
        assert tested.nakayama_residuals == sp.zeros(4)
        report[name] = {"matrix": serialize_matrix(matrix),
                        "determinant": str(tested.determinant), "relations": "all zero"}

    # Non-invertible homomorphisms must not be reported as isomorphisms.
    zero_check = check_map(sp.zeros(4), h, h)
    assert zero_check.relations_vanish_identically
    assert zero_check.determinant_status == "zero"
    assert not zero_check.is_unconditional_isomorphism
    # A non-scalar diagonal map is generally not a homomorphism.
    wrong = check_map(sp.diag(2, 1, 1, 1), h, h)
    assert not wrong.relations_vanish_identically
    assert not wrong.is_unconditional_isomorphism
    # Identity is not a Q_h -> Q_{-h} homomorphism, even though nu agrees.
    sign_check = check_map(sp.eye(4), h, -h)
    assert sign_check.nakayama_residuals == sp.zeros(4)
    assert not sign_check.relations_vanish_identically
    report["negative_controls"] = {
        "zero_matrix": "relations vanish; determinant zero; rejected",
        "diag_2_1_1_1": nonzero_residuals(wrong.relation_residuals),
        "identity_Qh_to_Qminus_h": nonzero_residuals(sign_check.relation_residuals),
    }
    try:
        check_map(sp.eye(4), 0, 0)
    except ValueError:
        report["negative_controls"]["zero_parameter"] = "rejected as outside Q family"
    else:
        raise AssertionError("A zero Q parameter was accepted.")

    # For simple spectrum these are exhaustive matrix patterns when k^4=h^4.
    commute = sp.Matrix([[a, 0, 0, 0], [0, b, 0, 0],
                         [0, 0, c, d], [0, 0, -d, c]])
    anticommute = sp.Matrix([[0, a, 0, 0], [b, 0, 0, 0],
                             [0, 0, c, d], [0, 0, d, -c]])
    branches = {}
    for name, target, matrix in (("h", h, commute), ("minus_h", -h, commute),
                                  ("i_h", sp.I*h, anticommute),
                                  ("minus_i_h", -sp.I*h, anticommute)):
        tested = check_map(matrix, h, target)
        assert tested.nakayama_residuals == sp.zeros(4)
        normalized = _remove_nonzero_parameter_factors(tested.relation_residuals, h)
        data = {"matrix": serialize_matrix(matrix), "determinant": str(tested.determinant),
                "residuals": nonzero_residuals(tested.relation_residuals),
                "normalized_equations": [str(x) for x in normalized]}
        if name != "h":
            ideal = sp.groebner(normalized+[z*tested.determinant-1],
                                z, a, b, c, d, domain=sp.QQ_I)
            assert list(ideal) == [1]
            data["invertible_solution_exclusion"] = "Groebner basis of I+(z*det-1) is [1]"
        branches[name] = data
    report["simple_spectrum_same_fourth_power_branches"] = branches

    plus = sp.Matrix([0, 0, 1, sp.I])
    minus = sp.Matrix([0, 0, 1, -sp.I])
    anti = degree_two_normalizer(k)*(sp.kronecker_product(plus, minus)
                                     +sp.kronecker_product(minus, plus))
    expected_anti = sp.zeros(10, 1)
    expected_anti[ORDERED_WORDS.index((2, 2)), 0] = 2
    expected_anti[ORDERED_WORDS.index((3, 3)), 0] = 2
    assert anti == expected_anti
    report["opposite_lower_eigenline_anticommutator"] = "2*x3^2+2*x4^2 != 0 in PBW basis"
    report["generic_draft_conclusion"] = {
        "hypothesis": "h != 0 and h^8 != -1; k != 0",
        "isomorphism": "Q_h is graded-isomorphic to Q_k iff k=h",
        "automorphism_group": "G_m^2 x C_2, matrices torus and torus*involution",
        "outside_this_script": "h^8=-1: see verify_q_isomorphism.py for exhaustive-reduction identities",
    }
    out = Path(__file__).resolve().parents[1] / "research_inputs" / "q_isomorphism_certificate.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print("PASS: exact Q-family map checks and simple-spectrum branch exclusions")
    print("SCOPE: repeated-eigenvalue reduction is verified separately")
    print(out)


if __name__ == "__main__":
    main()
