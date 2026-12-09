"""Exact finite equations and orbit tests for verified quadratic base algebras.

All coefficients are used at the supplied field values. Passing symbolic
parameters as fraction-field coefficients is a generic calculation only.
This module does not decide AS regularity of an unverified relation space.
"""
from itertools import combinations
import sympy as s


def annihilator(relations):
    assert not relations.has(s.Float), 'exact coefficients required'
    assert relations.shape == (16, 6) and relations.rank() == 6
    basis = relations.T.nullspace()
    result = s.Matrix.vstack(*(v.T for v in basis))
    assert result.shape == (10, 16) and result.rank() == 10
    assert result*relations == s.zeros(10, 6)
    return result


def zero_matrix(matrix):
    return matrix.applyfunc(s.cancel) == s.zeros(*matrix.shape)


def admissibility_equations(relations):
    """Construct the actual 16-variable unipotent chart (not an AS test)."""
    variables = s.symbols('atlas_g:16')
    g = s.Matrix(4, 4, variables)
    raw = list((g-s.eye(4))**4)
    raw += list(annihilator(relations)*s.kronecker_product(g, g)*relations)
    polynomials = [s.expand(p) for p in raw if s.expand(p) != 0]
    assert len(polynomials) <= 76
    return {'variables': variables, 'matrix': g, 'polynomials': polynomials}


def validate_point(relations, g):
    assert g.shape == (4, 4)
    assert not g.has(s.Float), 'exact coefficients required'
    assert zero_matrix((g-s.eye(4))**4), 'matrix is not unipotent'
    assert zero_matrix(annihilator(relations)*s.kronecker_product(g, g)*relations), 'unipotent matrix is not a base automorphism'
    assert s.cancel(g.det()) == 1


def twisted_relations(relations, g):
    validate_point(relations, g)
    n = g-s.eye(4)
    h = s.eye(4)+n/4-3*n**2/32+7*n**3/128
    hi = s.eye(4)-n/4+5*n**2/32-15*n**3/128
    assert zero_matrix(h**4-g) and zero_matrix(h*hi-s.eye(4))
    return s.kronecker_product(s.eye(4), hi)*relations


def intertwiner_basis(g, other_g):
    unknowns = s.symbols('atlas_x:16')
    x = s.Matrix(4, 4, unknowns)
    matrix, _ = s.linear_eq_to_matrix(list(x*g-other_g*x), unknowns)
    basis = [s.Matrix(4, 4, list(v)) for v in matrix.nullspace()]
    assert all(zero_matrix(x*g-other_g*x) for x in basis)
    return basis


def equations(relations, g, other_relations, other_g, include_relations=True):
    validate_point(relations, g)
    validate_point(other_relations, other_g)
    basis = intertwiner_basis(g, other_g)
    t = s.symbols('atlas_t:'+str(len(basis)))
    z = s.Symbol('atlas_det_inverse')
    x = s.zeros(4)
    for a, e in zip(t, basis):
        x += a*e
    polynomials = []
    if include_relations:
        matrix = annihilator(other_relations)*s.kronecker_product(x, x)*relations
        polynomials.extend(s.expand(v) for v in matrix if s.cancel(v) != 0)
    determinant = s.expand(x.det())
    polynomials.append(z*determinant-1)
    assert len(polynomials) <= 61
    return {'basis': basis, 'matrix': x, 'variables': (z,)+t,
            'polynomials': polynomials, 'determinant': determinant}


def query(relations, g, other_relations, other_g, domain=s.QQ, include_relations=True):
    assert domain.is_Field, 'Groebner comparison uses a coefficient field'
    result = equations(relations, g, other_relations, other_g, include_relations)
    gb = s.groebner(result['polynomials'], *result['variables'], order='grevlex', domain=domain)
    unit = len(gb.polys) == 1 and gb.polys[0].as_expr() == 1
    result.update({'groebner_basis': gb, 'isomorphic': not unit})
    return result


def witness(relations, g, other_relations, other_g, x):
    assert s.cancel(x.det()) != 0
    assert zero_matrix(x*g-other_g*x)
    assert zero_matrix(annihilator(other_relations)*s.kronecker_product(x, x)*relations)
    # The very same matrix must preserve the actual right-twisted relations.
    source = twisted_relations(relations, g)
    target = twisted_relations(other_relations, other_g)
    assert zero_matrix(annihilator(target)*s.kronecker_product(x, x)*source)


def krull_dimension(groebner_basis):
    """Dimension from minimal coordinate primes of the initial monomial ideal."""
    gb = groebner_basis
    n = len(gb.gens)
    supports = []
    for polynomial in gb.polys:
        exponent = polynomial.monoms(order=gb.order)[0]
        support = frozenset(i for i, e in enumerate(exponent) if e)
        if not support:
            return -1
        supports.append(support)
    for height in range(n+1):
        for subset in combinations(range(n), height):
            hit = set(subset)
            if all(hit & support for support in supports):
                return n-height
    raise AssertionError('no coordinate prime covers the leading ideal')
