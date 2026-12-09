"""Exact degree-three tangent matrices for quadratic four-generator algebras.

Input: a 16 by 6 relation matrix over QQ, with optional derivative matrices
of the same size. Rows use lexicographic tensor words on {0,1,2,3}; columns
are the supplied ordered relation basis. No PBW rewriting is assumed.
An optional coefficient_domain accepts a SymPy algebraic number field, for
example QQ.algebraic_field(sqrt(-3)); QQ remains the default. Algebraic-field
RREF, zero checks, and determinants use DomainMatrix over that exact field.

For rank(mu)=44, construct the 80 by 60 tangent matrix of the necessary
determinantal scheme rank(mu)<=44 in Gr(6,16). The degree-two and degree-three
quotient bases are chosen by exact RREF. This is not a test of AS regularity
or of higher-degree flatness. Use an independent all-parameter theorem to
apply the local-dimension/tangent-dimension component criterion.

Only SymPy is required. All coefficients are checked to belong to the stated
exact field; floating-point inputs are rejected. No files or external assets
are read or written.
"""

from functools import lru_cache
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix


WORDS2 = tuple(product(range(4), repeat=2))
WORDS3 = tuple(product(range(4), repeat=3))
WORD_INDEX2 = {word: i for i, word in enumerate(WORDS2)}
WORD_INDEX3 = {word: i for i, word in enumerate(WORDS3)}


def relation_matrix(relations):
    """Make a symbolic 16 by 6 matrix from six {quadratic_word: coefficient} maps."""
    if len(relations) != 6:
        raise ValueError("Exactly six ordered quadratic relations are required")
    matrix = sp.zeros(16, 6)
    for column, polynomial in enumerate(relations):
        for word, coefficient in polynomial.items():
            matrix[WORD_INDEX2[word], column] += sp.sympify(coefficient)
    return matrix


def _coefficient_field(coefficient_domain=None):
    field = sp.QQ if coefficient_domain is None else coefficient_domain
    if not (getattr(field, "is_QQ", False) or getattr(field, "is_AlgebraicField", False)):
        raise ValueError("coefficient_domain must be QQ or an algebraic number field")
    return field


@lru_cache(maxsize=16384)
def _field_entry(entry, field):
    """Exact conversion; repeated algebraic entries occur in all tensor blocks."""
    return field.from_sympy(entry)


def _domain_matrix(matrix, field):
    # Construct directly in the stated field.  The cached scalar conversion
    # avoids repeatedly finding the same algebraic number during tensor loops.
    rows = {}
    for (row, column), entry in matrix.todok().items():
        value = _field_entry(entry, field)
        if value:
            rows.setdefault(row, {})[column] = value
    return DomainMatrix.from_dod(rows, matrix.shape, field)


def _field_matrix(matrix, shape=None, coefficient_domain=None):
    field = _coefficient_field(coefficient_domain)
    matrix = sp.Matrix(matrix)
    if shape is not None and matrix.shape != shape:
        raise ValueError(f"Expected shape {shape}, got {matrix.shape}")
    if any(entry.has(sp.Float) for entry in matrix):
        raise ValueError("Floating-point coefficients are not allowed")
    if field.is_QQ:
        if any(entry.is_Rational is not True for entry in matrix):
            raise ValueError("Evaluate all coefficients in QQ or specify coefficient_domain")
        return matrix
    return _domain_matrix(matrix, field).to_Matrix()


def _field_rref(matrix, field):
    if field.is_QQ:
        return matrix.rref()
    echelon, pivots = _domain_matrix(matrix, field).rref()
    return echelon.to_Matrix(), pivots


def _field_zero(matrix, field):
    if field.is_QQ:
        return matrix == sp.zeros(*matrix.shape)
    return _domain_matrix(matrix, field).is_zero_matrix


def _field_det(matrix, field):
    if field.is_QQ:
        return matrix.det(method="domain-ge")
    return field.to_sympy(_domain_matrix(matrix, field).det())


def quotient_projection(matrix, *, coefficient_domain=None):
    """Return V/im(matrix) projection and free-word indices, using RREF(matrix.T)."""
    field = _coefficient_field(coefficient_domain)
    matrix = _field_matrix(matrix, coefficient_domain=field)
    echelon, pivots = _field_rref(matrix.T, field)
    free = [column for column in range(matrix.rows) if column not in pivots]
    normal = sp.zeros(len(free), matrix.rows)
    for i, column in enumerate(free):
        normal[i, column] = 1
        for row, pivot in enumerate(pivots):
            normal[i, pivot] = -echelon[row, column]
    assert _field_zero(normal * matrix, field)
    return normal, free


def rank_minor(matrix, *, coefficient_domain=None):
    """Exact rank and a canonical nonzero maximal minor, with zero-based indices.

    Select the RREF pivot columns; select row indices by applying the same
    rule to the transpose of this column submatrix. The empty minor is 1.
    """
    field = _coefficient_field(coefficient_domain)
    matrix = _field_matrix(matrix, coefficient_domain=field)
    columns = list(_field_rref(matrix, field)[1])
    rows = list(_field_rref(matrix[:, columns].T, field)[1])
    assert len(rows) == len(columns)
    determinant = _field_det(matrix.extract(rows, columns), field)
    assert determinant != 0
    return {
        "rank": len(columns),
        "rows_zero_based": rows,
        "columns_zero_based": columns,
        "determinant": str(determinant),
    }


def build_tangent_data(relation, derivative_matrices=(), *, coefficient_domain=None):
    """Build mu, its kernel, Theta, orbit and parameter derivatives exactly.

    ``relation`` and each derivative matrix must have shape (16,6). The
    derivative is that of the given relation basis, before projection to A_2.
    mu columns: x_a*r_j in (a,j) order, then r_j*x_a in (j,a) order.
    Theta columns: (relation j, free quadratic word) in that order.
    Theta rows: (RREF kernel vector, free cubic word) in that order.
    Orbit columns: E_ab, in (a,b) order, sending x_b to x_a.
    """
    field = _coefficient_field(coefficient_domain)
    relation = _field_matrix(relation, (16, 6), field)
    derivatives = [_field_matrix(matrix, (16, 6), field)
                   for matrix in derivative_matrices]
    quotient2, free2 = quotient_projection(relation, coefficient_domain=field)
    if len(free2) != 10:
        raise ValueError("The six relation columns must be independent")

    mu = sp.zeros(64, 48)
    for a in range(4):
        for j in range(6):
            for index, word in enumerate(WORDS2):
                mu[WORD_INDEX3[(a,) + word], 6 * a + j] = relation[index, j]
                mu[WORD_INDEX3[word + (a,)], 24 + 4 * j + a] = relation[index, j]
    quotient3, free3 = quotient_projection(mu, coefficient_domain=field)
    echelon, pivots = _field_rref(mu, field)
    free_kernel = [column for column in range(mu.cols) if column not in pivots]
    kernel_vectors = []
    for column in free_kernel:
        vector = sp.zeros(mu.cols, 1)
        vector[column] = 1
        for row, pivot in enumerate(pivots):
            vector[pivot] = -echelon[row, column]
        kernel_vectors.append(vector)
    if len(free3) != 20 or len(kernel_vectors) != 4:
        raise ValueError("This certificate requires rank(mu)=44")
    syzygies = sp.Matrix.hstack(*kernel_vectors)
    assert _field_zero(mu * syzygies, field)

    theta = sp.zeros(80, 60)
    for j in range(6):
        for m, index in enumerate(free2):
            quadratic = WORDS2[index]
            for t in range(4):
                value = sp.zeros(20, 1)
                for a in range(4):
                    value += syzygies[6 * a + j, t] * quotient3[:, WORD_INDEX3[(a,) + quadratic]]
                    value += syzygies[24 + 4 * j + a, t] * quotient3[:, WORD_INDEX3[quadratic + (a,)]]
                theta[20 * t:20 * (t + 1), 10 * j + m] = _field_matrix(value, coefficient_domain=field)

    orbit = sp.zeros(60, 16)
    for target in range(4):
        for source in range(4):
            for j in range(6):
                derivative = sp.zeros(16, 1)
                for index, word in enumerate(WORDS2):
                    for slot in range(2):
                        if word[slot] == source:
                            changed = word[:slot] + (target,) + word[slot + 1:]
                            derivative[WORD_INDEX2[changed]] += relation[index, j]
                orbit[10 * j:10 * (j + 1), 4 * target + source] = _field_matrix(
                    quotient2 * derivative, coefficient_domain=field)

    parameters = sp.zeros(60, len(derivatives))
    for column, derivative in enumerate(derivatives):
        for j in range(6):
            parameters[10 * j:10 * (j + 1), column] = _field_matrix(
                quotient2 * derivative[:, j], coefficient_domain=field)
    return {
        "relation_matrix": relation,
        "mu": mu,
        "syzygies": syzygies,
        "quotient2": quotient2,
        "quotient3": quotient3,
        "normal2_words": [WORDS2[index] for index in free2],
        "normal3_words": [WORDS3[index] for index in free3],
        "theta": theta,
        "orbit": orbit,
        "parameters": parameters,
        "coefficient_domain": field,
    }


def certificate_report(data, *, coefficient_domain=None):
    """Check tangent containment and return JSON-ready exact rank certificates.

    Parameter columns must preserve the degree-three rank condition to first
    order. This is checked here; it is not assumed from how they were made.
    The caller must decide whether the expected ranks imply a component.
    """
    field = _coefficient_field(coefficient_domain if coefficient_domain is not None
                               else data.get("coefficient_domain"))
    theta, orbit, parameters = data["theta"], data["orbit"], data["parameters"]
    assert _field_zero(theta * orbit, field)
    assert _field_zero(theta * parameters, field)
    theta_minor = rank_minor(theta, coefficient_domain=field)
    return {
        "coefficient_field": str(field),
        "quotient2_words": ["".join(map(str, word)) for word in data["normal2_words"]],
        "quotient3_words": ["".join(map(str, word)) for word in data["normal3_words"]],
        "degree3_map_shape": list(data["mu"].shape),
        "degree3_rank_minor": rank_minor(data["mu"], coefficient_domain=field),
        "degree3_kernel_dimension": data["syzygies"].cols,
        "tangent_constraint_shape": list(theta.shape),
        "tangent_rank_minor": theta_minor,
        "tangent_dimension": 60 - theta_minor["rank"],
        "orbit_rank_minor": rank_minor(orbit, coefficient_domain=field),
        "parameter_rank_minor": rank_minor(parameters, coefficient_domain=field),
        "saturated_family_rank_minor": rank_minor(orbit.row_join(parameters), coefficient_domain=field),
        "theta_orbit_zero": True,
        "theta_parameters_zero": True,
    }
