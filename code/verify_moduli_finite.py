#!/usr/bin/env python3
"""Exact component certificates for the FB1, PH1, OS1 and RO3 terminals.

Run from the repository root: python3 code/verify_moduli_finite.py

This reconstructs the actual Koszul degree-four top from the six relations,
and obtains Nakayama from (nu tensor I^3) tau(w) = -w.  It certifies sixteen
rigid FB1 points, eight rigid PH1 points, and eight one-parameter Clifford--Ore
families.  One rigid FB1 point is explicitly identified with the Type H point
already certified by verify_moduli_rigid_h.py; it must not be counted twice.

The source AS inputs are independent of these finite tangent calculations:
research/proofs/SEMISIMPLE_FOURTH_ROOT_BINARY_PLANE_COMPLETE.tex (FB1),
SEMISIMPLE_DIRECT338_POSITIVE_HYPERPLANE_COMPLETE.tex (PH1), and the
three-dimensional regular Clifford base D_rho in
SEMISIMPLE_DIRECT323_SIMPLE_ORDER16.tex.  Every member of the one-parameter
families is a diagonal Ore extension of D_rho.  Source proofs, global AS
regularity, and all-isomorphism assertions are not replaced by this checker.

All calculations are exact in QQ(i) or QQ(zeta_8); the OS1/RO3 inclusion checks
also use QQ(zeta_16).  No external certificates are read or written.  The
output reports canonical maximal minors and the actual scope of every check.
"""

from itertools import product
import json

import sympy as sp

from moduli_tangent import (
    WORDS2, WORD_INDEX2, _domain_matrix, _field_matrix, _field_rref,
    _field_zero, build_tangent_data, certificate_report, quotient_projection,
    rank_minor, relation_matrix,
)
from verify_moduli_rigid_h import relations as type_h_relations
from verify_moduli_sklyanin import symbolic_relations as sklyanin_relations
from verify_moduli_twists import exceptional_twist_relations, order_four_relations


I = sp.I
ZETA8 = (1 + I) / sp.sqrt(2)
F4 = sp.QQ.algebraic_field(I)
F8 = sp.QQ.algebraic_field(ZETA8)


def fb_relations(alpha, beta, rho, epsilon):
    """Generator order (a,b,c,d); epsilon is 0 or 1."""
    return relation_matrix([
        {(1, 1): 1, (3, 3): 1, (0, 0): epsilon},
        {(1, 3): 1, (3, 1): rho**2, (2, 2): 1},
        {(2, 3): 1, (3, 2): rho},
        {(0, 1): 1, (1, 0): -alpha},
        {(0, 3): 1, (3, 0): alpha*rho**2},
        {(0, 2): 1, (2, 0): -beta*rho},
    ])


def ph_relations(zeta, p, h):
    """Generator order (x,y,z,t)."""
    return relation_matrix([
        {(3, 3): 1, (0, 1): 1, (1, 0): -p},
        {(3, 0): 1, (0, 3): -p*h},
        {(3, 1): 1, (1, 3): -h},
        {(2, 0): 1, (0, 2): -1, (1, 1): zeta},
        {(2, 1): 1, (1, 2): -zeta},
        {(2, 2): 1, (0, 0): -p/zeta},
    ])


def degree_four_top_and_nakayama(data):
    """Reconstruct W_3, W_4 and nu from the actual relation intersections.

    The degree-four matrix has columns V tensor W_3, followed by W_3 tensor V.
    A one-dimensional kernel gives their intersection, with the sign supplied
    by the kernel itself.  No candidate cyclic tensor or expected nu is input.
    """
    field = data['coefficient_domain']
    w3 = _field_matrix(data['mu'][:, :24] * data['syzygies'][:24, :],
                       coefficient_domain=field)
    left, right = sp.zeros(256, 16), sp.zeros(256, 16)
    for letter, column in product(range(4), repeat=2):
        for word in range(64):
            left[64*letter + word, 4*letter + column] = w3[word, column]
            right[4*word + letter, 4*column + letter] = w3[word, column]
    matrix = left.row_join(right)
    echelon, pivots = _field_rref(matrix, field)
    free = [j for j in range(32) if j not in pivots]
    assert len(pivots) == 31 and len(free) == 1
    kernel = sp.zeros(32, 1)
    kernel[free[0]] = 1
    for row, pivot in enumerate(pivots):
        kernel[pivot] = -echelon[row, free[0]]
    assert _field_zero(matrix * kernel, field)
    top = _field_matrix(left * kernel[:16, :], coefficient_domain=field)
    tail = sp.Matrix(64, 4, lambda word, letter: top[4*word + letter])
    head = sp.Matrix(64, 4, lambda word, letter: top[64*letter + word])
    rows = list(_field_rref(tail.T, field)[1])
    assert len(rows) == 4
    solved = _domain_matrix(tail[rows, :], field).inv().matmul(
        _domain_matrix(head[rows, :], field))
    nu = _field_matrix(-solved.to_Matrix().T, coefficient_domain=field)
    assert _field_zero(tail*nu.T + head, field)
    return top, nu, {
        'degree_four_intersection_matrix_shape': [256, 32],
        'degree_four_intersection_rank': 31,
        'top_dimension': 1,
        'nakayama_rows_column_images': [[str(v) for v in nu.row(j)]
                                        for j in range(4)],
        'nakayama_equations_checked': 256,
    }


def degree_one_center(data):
    blocks = []
    for generator in range(4):
        commutator = sp.zeros(16, 4)
        for coefficient in range(4):
            commutator[WORD_INDEX2[(coefficient, generator)], coefficient] += 1
            commutator[WORD_INDEX2[(generator, coefficient)], coefficient] -= 1
        blocks.append(data['quotient2'] * commutator)
    matrix = sp.Matrix.vstack(*blocks)
    minor = rank_minor(matrix, coefficient_domain=data['coefficient_domain'])
    return {'dimension': 4-minor['rank'], 'constraint_minor': minor}


def _equal_in_field(left, right, field):
    assert _field_zero(left-right, field)


def _symbolic_zero(matrix):
    assert all(sp.expand(sp.simplify(v)) == 0 for v in matrix)


def _symbolic_projection(relation):
    echelon, pivots = relation.T.rref()
    free = [j for j in range(16) if j not in pivots]
    assert len(pivots) == 6
    quotient = sp.zeros(10, 16)
    for j, column in enumerate(free):
        quotient[j, column] = 1
        for row, pivot in enumerate(pivots):
            quotient[j, pivot] = -echelon[row, column]
    _symbolic_zero(quotient * relation)
    return quotient


def verify_rigid_points():
    reports = []
    for alpha, beta, power in product((1, -1), (I, -I), range(4)):
        rho = I**power
        data = build_tangent_data(fb_relations(alpha, beta, rho, 1),
                                  coefficient_domain=F4)
        report = certificate_report(data)
        assert report['degree3_rank_minor']['rank'] == 44
        assert report['tangent_rank_minor']['rank'] == 45
        assert report['orbit_rank_minor']['rank'] == 15
        _, nu, top_report = degree_four_top_and_nakayama(data)
        _equal_in_field(nu, sp.diag(alpha, alpha, beta, -alpha), F4)
        center = degree_one_center(data)
        assert center['dimension'] == int(alpha == 1 and beta*rho == 1)
        reports.append({
            'family': 'FB1_epsilon_one',
            'parameters': {'alpha': str(alpha), 'beta': str(beta),
                           'rho': str(rho)},
            'certificate': report, 'top': top_report, 'center': center,
        })
    for zeta, p, sign in product((I, -I), (I, -I), (1, -1)):
        h = sign * (ZETA8**3 if p == I else ZETA8)
        data = build_tangent_data(ph_relations(zeta, p, h),
                                  coefficient_domain=F8)
        report = certificate_report(data)
        assert report['degree3_rank_minor']['rank'] == 44
        assert report['tangent_rank_minor']['rank'] == 45
        assert report['orbit_rank_minor']['rank'] == 15
        _, nu, top_report = degree_four_top_and_nakayama(data)
        _equal_in_field(nu, sp.diag(1, 1, 1, -1), F8)
        center = degree_one_center(data)
        assert center['dimension'] == 0
        reports.append({
            'family': 'PH1',
            'parameters': {'zeta': str(zeta), 'p': str(p), 'h': str(sp.expand(h))},
            'certificate': report, 'top': top_report, 'center': center,
        })
    return reports


def verify_type_h_overlap_and_sklyanin_separation():
    # Columns give a,b,c,d in the old (x1,x2,x3,z) coordinates.
    change = sp.Matrix([[0, 1, 0, 0], [0, 0, 0, I],
                        [0, 0, I, 0], [I/2, sp.Rational(1, 2), 0, 0]])
    target = type_h_relations()
    quotient, _ = quotient_projection(target, coefficient_domain=F4)
    assert change.det() == -I/2
    _equal_in_field(quotient * sp.kronecker_product(change, change)
                    * fb_relations(1, -I, I, 1), sp.zeros(10, 6), F4)
    data = build_tangent_data(target, coefficient_domain=F4)
    _, nu, h_top = degree_four_top_and_nakayama(data)
    _equal_in_field(nu, sp.diag(1, -1, -I, 1), F4)
    sklyanin = []
    field = sp.QQ.algebraic_field(sp.sqrt(-3))
    variable = sp.Symbol('lambda')
    for exponent in (1, 2):
        data = build_tangent_data(exceptional_twist_relations(exponent),
                                  coefficient_domain=field)
        _, nu, top_report = degree_four_top_and_nakayama(data)
        polynomial = sp.expand(nu.charpoly(variable).as_expr())
        scalar = (-1 + (-1)**exponent*sp.sqrt(-3))/2
        expected = (variable-1)*(variable-scalar)*(variable**2+variable+1)
        assert sp.expand(polynomial - expected) == 0
        _equal_in_field(nu**3, sp.eye(4), field)
        top_report['characteristic_polynomial'] = str(sp.factor(polynomial))
        top_report['nakayama_determinant'] = str(scalar)
        sklyanin.append(top_report)
    scalar_samples = []
    ordinary, _ = sklyanin_relations(sp.Rational(2), sp.Rational(3))
    infinity, _, _, _ = order_four_relations(sp.Rational(2), sp.Rational(3))
    for name, relation, sign in (('ordinary_Sklyanin', ordinary, 1),
                                  ('S_infinity', infinity, -1)):
        data = build_tangent_data(relation)
        _, nu, top_report = degree_four_top_and_nakayama(data)
        assert nu == sign*sp.eye(4)
        scalar_samples.append({'family': name, 'top': top_report})
    return {
        'type_H_is_FB1': {'alpha': '1', 'beta': '-I', 'rho': 'I', 'epsilon': 1},
        'change_columns_a_b_c_d': [[str(v) for v in change.row(j)] for j in range(4)],
        'change_determinant': '-I/2', 'type_H_top': h_top,
        'exceptional_sklyanin_tops': sklyanin,
        'scalar_nakayama_samples': scalar_samples,
        'scalar_sample_scope': 'Finite representative checks; whole-family cyclicity is a separate input.',
        'counting_warning': 'The Type H orbit is already one of the sixteen FB1 points.',
    }


def verify_family_nakayama_symbolically(kappa, rho, top_at_two):
    """All s != 0, not just the point used for the tangent certificate."""
    parameter = sp.Symbol('s', nonzero=True)
    relation = fb_relations(parameter, kappa*parameter, rho, 0)
    top = sp.zeros(256, 1)
    for index, word in enumerate(product(range(4), repeat=4)):
        exponent = sum(slot for slot, letter in enumerate(word) if letter == 0)
        top[index] = sp.expand(top_at_two[index] * (parameter/2)**exponent)
    quotient = _symbolic_projection(relation)
    for placement in (
        sp.kronecker_product(quotient, sp.eye(16)),
        sp.kronecker_product(sp.eye(4), quotient, sp.eye(4)),
        sp.kronecker_product(sp.eye(16), quotient),
    ):
        _symbolic_zero(placement * top)
    nu = sp.diag(parameter**-3, parameter, kappa*parameter, -parameter)
    tail = sp.Matrix(64, 4, lambda word, letter: top[4*word + letter])
    head = sp.Matrix(64, 4, lambda word, letter: top[64*letter + word])
    _symbolic_zero(tail * nu.T + head)
    assert sp.simplify(nu.det() + kappa) == 0
    return {'coefficient_ring': 'QQ(i)[s,s^-1]',
            'nakayama_diagonal': ['s^-3', 's', f'({kappa})*s', '-s'],
            'nakayama_determinant': str(-kappa),
            'all_three_relation_placements_zero': True,
            'all_256_nakayama_equations_zero': True}


def verify_clifford_ore_families():
    parameter = sp.Symbol('s', nonzero=True)
    reports = []
    for kappa, power in product((I, -I), range(4)):
        rho = I**power
        relation = fb_relations(parameter, kappa*parameter, rho, 0)
        data = build_tangent_data(relation.subs(parameter, 2),
            [relation.diff(parameter).subs(parameter, 2)], coefficient_domain=F4)
        report = certificate_report(data)
        assert report['degree3_rank_minor']['rank'] == 44
        assert report['tangent_rank_minor']['rank'] == 45
        assert report['orbit_rank_minor']['rank'] == 14
        assert report['parameter_rank_minor']['rank'] == 1
        assert report['saturated_family_rank_minor']['rank'] == 15
        top, nu, top_report = degree_four_top_and_nakayama(data)
        _equal_in_field(nu, sp.diag(sp.Rational(1, 8), 2, 2*kappa, -2), F4)
        symbolic = verify_family_nakayama_symbolically(kappa, rho, top)
        reports.append({'family': 'Clifford_Ore', 'kappa': str(kappa),
            'rho': str(rho), 'parameter': '2', 'certificate': report,
            'top': top_report, 'all_parameter_nakayama': symbolic})
    # The already established Q/V Nakayama formulas have determinant -1.
    h = sp.Symbol('h', nonzero=True)
    for name in ('Q', 'V'):
        nu = sp.Matrix([[h**2 if name == 'Q' else -h**2, 0, 0, 0],
                        [0 if name == 'Q' else h**2, -h**2 if name == 'Q' else h**2, 0, 0],
                        [0, 0, 0, -h**-2], [0, 0, h**-2, 0]])
        assert sp.simplify(nu.det()) == -1
    return reports


def verify_fb_twist_normalizations():
    checked_rigid = checked_parameter_families = 0
    for alpha, beta, power, eta, chi_power in product(
            (1, -1), (I, -I), range(4), (1, -1), range(4)):
        rho, chi = I**power, I**chi_power
        source = fb_relations(alpha, beta, rho, 1)
        automorphism = sp.diag(eta, 1, chi, chi**2)
        root_eta = 1 if eta == 1 else I
        change = sp.diag(root_eta, 1, chi**-1, chi**-1)
        target = fb_relations(eta*alpha, eta*beta, chi*rho, 1)
        quotient, _ = quotient_projection(source, coefficient_domain=F4)
        _equal_in_field(quotient*sp.kronecker_product(automorphism, automorphism)*source,
                        sp.zeros(10, 6), F4)
        twisted = sp.kronecker_product(change, change)*sp.kronecker_product(
            sp.eye(4), automorphism.inv())*source
        target_quotient, _ = quotient_projection(target, coefficient_domain=F4)
        _equal_in_field(target_quotient*twisted, sp.zeros(10, 6), F4)
        checked_rigid += 1
    parameter, ratio = sp.symbols('s A', nonzero=True)
    for kappa, power, chi_power in product((I, -I), range(4), range(4)):
        rho, chi = I**power, I**chi_power
        source = fb_relations(parameter, kappa*parameter, rho, 0)
        automorphism = sp.diag(ratio, 1, chi, chi**2)
        change = sp.diag(1, 1, chi**-1, chi**-1)
        target = fb_relations(parameter/ratio, kappa*parameter/ratio, chi*rho, 0)
        quotient = _symbolic_projection(source)
        _symbolic_zero(quotient*sp.kronecker_product(automorphism, automorphism)*source)
        twisted = sp.kronecker_product(change, change)*sp.kronecker_product(
            sp.eye(4), automorphism.inv())*source
        _symbolic_zero(_symbolic_projection(target)*twisted)
        checked_parameter_families += 1
    return {'rigid_root_cases_checked': checked_rigid,
            'rigid_parameter_map': '(alpha,beta,rho) -> (eta*alpha,eta*beta,chi*rho)',
            'Laurent_parameter_cases_checked': checked_parameter_families,
            'family_parameter_map': '(s,kappa,rho) -> (s/A,kappa,chi*rho)',
            'scope': 'Actual whole-Aut image uses the separate full-Aut proof.'}


def verify_os_ro_inclusions():
    zeta16 = sp.exp(I*sp.pi/8)
    field = sp.QQ.algebraic_field(zeta16)
    swap = sp.eye(4)
    swap[:, 1], swap[:, 2] = sp.eye(4)[:, 2], sp.eye(4)[:, 1]
    counts = {'OS1': 0, 'RO3': 0}
    for exponent, power in product(range(1, 16, 2), range(4)):
        z, rho = zeta16**exponent, I**power
        os = relation_matrix([
            {(1, 3): 1, (3, 1): rho**-2, (2, 2): 1},
            {(2, 3): 1, (3, 2): rho}, {(1, 1): 1, (3, 3): 1},
            {(0, 1): 1, (1, 0): -z**5},
            {(0, 2): 1, (2, 0): z*rho},
            {(0, 3): 1, (3, 0): z**5*rho**-2},
        ])
        fb = fb_relations(z**5, -z, rho, 0)
        _equal_in_field(os, fb[:, [1, 2, 0, 3, 5, 4]], field)
        assert field.from_sympy((-z**-4)**2 + 1) == field.zero
        counts['OS1'] += 1
        if exponent not in (1, 3):
            continue
        ro = relation_matrix([
            {(1, 1): 1, (2, 3): 1, (3, 2): rho**-2},
            {(1, 3): 1, (3, 1): rho}, {(2, 2): 1, (3, 3): 1},
            {(0, 1): 1, (1, 0): -z*rho},
            {(0, 2): 1, (2, 0): -z**5},
            {(0, 3): 1, (3, 0): z**5*rho**-2},
        ])
        fb = fb_relations(z**5, z, rho, 0)
        _equal_in_field(sp.kronecker_product(swap, swap)*ro,
                        fb[:, [1, 2, 0, 5, 3, 4]], field)
        assert field.from_sympy((z**-4)**2 + 1) == field.zero
        counts['RO3'] += 1
    return {'cases_checked': counts, 'OS1_parameters': 's=z^5, kappa=-z^-4',
            'RO3_parameters_after_b_c_swap': 's=z^5, kappa=z^-4'}


def verify_ph_clifford_inclusions():
    flip = sp.zeros(16)
    for index, (a, b) in enumerate(WORDS2):
        flip[WORD_INDEX2[(b, a)], index] = 1
    for exponent in (1, 3, 5, 7):
        gamma = ZETA8**exponent
        source = ph_relations(-gamma**2, gamma**2, -gamma**3)
        automorphism = sp.diag(gamma**4, gamma**-2, 1, gamma)
        quotient, _ = quotient_projection(source, coefficient_domain=F8)
        _equal_in_field(quotient*sp.kronecker_product(automorphism, automorphism)*source,
                        sp.zeros(10, 6), F8)
        twisted = sp.kronecker_product(sp.eye(4), automorphism.inv())*source
        _equal_in_field(flip*twisted, twisted, F8)
    return {'cases_checked': 4,
            'conditions': 'gamma^4=-1, p=gamma^2, zeta=-gamma^2, h=-gamma^3',
            'twisted_relations_all_symmetric': True,
            'remaining_PH1_twist_images': 'not decomposed by this checker'}


def verify():
    return {
        'status': 'PASS',
        'scope': 'Exact local component certificates, top/Nakayama reconstruction, and stated explicit identifications. AS proofs and nonisomorphism proofs are separate manuscript inputs.',
        'rigid_points': verify_rigid_points(),
        'existing_component_comparison': verify_type_h_overlap_and_sklyanin_separation(),
        'one_parameter_components': verify_clifford_ore_families(),
        'whole_FB_twist_normalizations': verify_fb_twist_normalizations(),
        'OS_RO_inclusions': verify_os_ro_inclusions(),
        'PH_partial_Clifford_inclusions': verify_ph_clifford_inclusions(),
    }


if __name__ == '__main__':
    print(json.dumps(verify(), ensure_ascii=False, indent=2))
