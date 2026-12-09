#!/usr/bin/env python3
"""Exact finite-atlas tests against proved same-Jordan orbit distinctions."""
import argparse
import hashlib
import json
from pathlib import Path
import time

import sympy as s
import quadratic_unipotent_atlas as atlas
from verify_central_bc_unipotent_lifts import base_relations as bc_relations
from verify_central_square_unipotent_lifts import base_relations as square_relations
from verify_central_bc_unipotent_lifts import block

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/finite_unipotent_atlas.json'


def verify(write=False):
    start = time.monotonic()
    i2, i4, z = s.eye(2), s.eye(4), s.zeros(2)
    n = s.Matrix([[0, 1], [0, 0]])
    e11, e21 = s.Matrix([[1, 0], [0, 0]]), s.Matrix([[0, 0], [1, 0]])
    rb, rs = bc_relations(), square_relations()
    rp = rs.copy()
    rp[0, 5] = 0
    square = lambda d: block(i2+n, d*e21, i2+n)
    bc_full = lambda d: block(i2, s.diag(1, d), i2)
    bc_j = lambda d: block(i2, s.Matrix([[1, 0], [d, 0]]), i2+n)
    chart = atlas.admissibility_equations(rs)
    assert len(chart['variables']) == 16 and len(chart['polynomials']) <= 76
    assert all(s.Poly(p, *chart['variables']).total_degree() <= 4 for p in chart['polynomials'])
    point = dict(zip(chart['variables'], list(square(1))))
    assert all(p.subs(point) == 0 for p in chart['polynomials'])
    cases = [('square_sign', rs, square(1), rs, square(-1), True, 4),
             ('square_same_Jordan_reject', rs, square(1), rs, square(2), False, -1),
             ('bc_det_sign', rb, bc_full(1), rb, bc_full(-1), True, 6),
             ('bc_det_reject', rb, bc_full(1), rb, bc_full(2), False, -1),
             ('bc_J_value_reject', rb, bc_j(1), rb, bc_j(2), False, -1),
             ('bc_J_sign_is_not_equivalence', rb, bc_j(1), rb, bc_j(-1), False, -1),
             ('bc_rank1_image_reject', rb, block(i2, e11, i2), rb,
              block(i2, s.Matrix([[1, 0], [1, 0]]), i2), False, -1),
             ('different_canonical_bases_same_Nakayama', rp, square(1), rs, square(1), False, -1)]
    reports = []
    for name, r, g, rr, gg, expected, expected_dimension in cases:
        query = atlas.query(r, g, rr, gg)
        assert query['isomorphic'] == expected, name
        dimension = atlas.krull_dimension(query['groebner_basis'])
        assert dimension == expected_dimension, (name, dimension, expected_dimension)
        reports.append({'case': name, 'accepted': expected, 'intertwiner_dimension': len(query['basis']),
                        'auxiliary_variables': len(query['variables']), 'equation_count': len(query['polynomials']),
                        'reduced_groebner_basis': [str(p.as_expr()) for p in query['groebner_basis'].polys],
                        'solution_dimension': dimension})
    flip = s.diag(1, 1, -1, -1)
    atlas.witness(rs, square(1), rs, square(-1), flip)
    swap = s.Matrix([[0, 1], [1, 0]])
    sign = block(swap, z, s.Matrix([[0, 1], [-1, 0]]))
    atlas.witness(rb, bc_full(1), rb, bc_full(-1), sign)
    gl_only = atlas.query(rs, square(1), rs, square(2), include_relations=False)
    assert gl_only['isomorphic'], 'same-Jordan control should be GL-conjugate'
    centralizers = []
    extra = block(i2, z, i2+n)
    for name, r, g, dimension in [('square_principal', rs, square(1), 4),
                                  ('bc_rank2', rb, bc_full(1), 6),
                                  ('bc_J_nonisotropic', rb, bc_j(1), 4),
                                  ('square_extra_component', rs, extra, 6)]:
        query = atlas.query(r, g, r, g)
        assert query['isomorphic'] and atlas.krull_dimension(query['groebner_basis']) == dimension
        atlas.witness(r, g, r, g, i4)
        centralizers.append({'case': name, 'dimension': dimension,
                             'matrix_space_dimension': len(query['basis']),
                             'all_equations': [str(p) for p in query['polynomials']],
                             'reduced_groebner_basis': [str(p.as_expr()) for p in query['groebner_basis'].polys]})
    atlas.witness(rs, extra, rs, extra, flip)  # The nonidentity component is retained.
    damaged = i4.copy()
    damaged[2, 0] = 1
    try:
        atlas.validate_point(rb, damaged)
    except AssertionError:
        pass
    else:
        raise AssertionError('nonautomorphism unipotent was admitted')
    damaged_r = rb.copy()
    damaged_r[0, 0] = s.Float('0.1')
    try:
        atlas.annihilator(damaged_r)
    except AssertionError:
        pass
    else:
        raise AssertionError('floating coefficients were admitted')
    cy = json.loads((ROOT/'certificates/cy_complete_certificate.json').read_text())
    assert cy['status'] == 'PASS' and len(cy['commutator_dimension_partition']) == 7
    assert len(cy['one_commutator_rankfour_all16_terminal_results']) == 16
    assert any('three finite dual ranks' in p for p in cy['essential_retained_conditions'])
    for dependency in cy['dependency_certificates']:
        path = ROOT/dependency['path']
        assert hashlib.sha256(path.read_bytes()).hexdigest() == dependency['sha256']
    paths = ['research/proofs/UNIPOTENT_UNTWIST.tex', 'research/proofs/CY_COMPLETE.tex',
             'research/proofs/CENTRAL_BC_UNIPOTENT_LIFTS.tex',
             'research/proofs/CENTRAL_SQUARE_UNIPOTENT_LIFTS.tex',
             'certificates/cy_complete_certificate.json', 'code/quadratic_unipotent_atlas.py']
    result = {'status': 'EXACT_FINITE_UNIPOTENT_ATLAS_CONTROLS',
              'pinned_inputs': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
              'eight_exact_orbit_queries': reports, 'four_full_centralizer_presentations': centralizers,
              'explicit_unipotent_chart': {'variables': 16, 'equations': len(chart['polynomials']), 'maximum_degree': 4,
                                            'actual_principal_point_satisfies_every_equation': True},
              'explicit_positive_witnesses_checked_on_actual_twisted_relations': [str(flip), str(sign)],
              'omitting_relation_constraints_wrongly_accepts_same_Jordan_pair': True,
              'nonautomorphism_and_float_controls': 'REJECTED',
              'CY_coverage_provenance': {'dependency_count': len(cy['dependency_certificates']),
                                          'all_hashes_checked': True, 'independent_proof_reaudit': False},
              'limits': ['The general finite atlas and the complete unipotent-Nakayama stratum use the written theorem and existing CY theorem.',
                         'These finite controls do not test AS regularity of an unverified relation space.',
                         'Scalar -I,+/-iI and other uncovered semisimple bases remain outside the global coverage.']}
    if write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS eight exact lift-orbit queries, four full centralizer ideals/dimensions, positive twisted witnesses,',
          'actual-Aut and float rejection, CY provenance;', round(time.monotonic()-start, 3), 'seconds', flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    verify(args.write)
