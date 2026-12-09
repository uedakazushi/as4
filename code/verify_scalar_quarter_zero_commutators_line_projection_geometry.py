"""Exact finite checks for the FIVE c0 positive-dimensional projection orbits.

Coverage is proved in SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_PROJECTION_GEOMETRY.tex.
The five full linear kernels are reconstructed, not taken on trust from fixtures.
Rank-six solutions, regularity and algebra isomorphisms remain separate tasks.
"""
import hashlib
import json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_projection_geometry'
a, b, c, d = Y
MODELS = {
    'binary_ranktwo': [a*a, b*b, a*c, a*d, b*c, b*d],
    'binary_rankone_zero': [a*b, b*b, a*c, a*d, b*c, b*d],
    'binary_rankone_nonzero': [a*b, b*b, a*c, a*d, b*d, b*c-a*a],
    'binary_full_mixed_rankone': [a*a, a*b, b*b, a*c, a*d, b*c],
    'binary_full_mixed_ranktwo': [a*a, a*b, b*b, a*c-b*d, a*d, b*c],
}
EXPECTED_DIMENSIONS = [17, 20, 17, 20, 18]
EXPECTED_SIGNATURES = [(2, 2, None), (2, 1, 0), (2, 1, 1),
                       (3, 0, 1), (3, 0, 2)]
MONOMIALS = [a*a, a*b, b*b, a*c, a*d, b*c, b*d]
rows = []
for (name, quadrics), dimension, signature in zip(
        MODELS.items(), EXPECTED_DIMENSIONS, EXPECTED_SIGNATURES):
    z = s.Matrix([[s.Poly(q, *Y).coeff_monomial(m) for q in quadrics]
                  for m in MONOMIALS])
    assert z.rank() == 6
    assert all(q.subs({a: 0, b: 0}) == 0 for q in quadrics)
    functional = z.T.nullspace()[0]
    binary = s.Matrix([[functional[0], functional[1]],
                       [functional[1], functional[2]]])
    mixed = s.Matrix([[functional[3], functional[4]],
                      [functional[5], functional[6]]])
    k = 6 - z[3:, :].rank()
    if binary.rank() == 2:
        residue = None
    elif binary.rank() == 1:
        radical = s.Matrix.hstack(*binary.nullspace())
        residue = (radical.T * mixed).rank()
    else:
        residue = mixed.rank()
    assert (k, binary.rank(), residue) == signature
    # Each c,d translation changes its mixed column by binary*(u,v).
    translation_map = s.diag(binary, binary)
    assert translation_map.rank() == 2 * binary.rank()
    expected = ([b, c, d], [1]) if name == 'binary_rankone_zero' else ([1], [1])
    outside_charts = []
    for axis, generators in zip((a, b), expected):
        variables = [x for x in Y if x != axis]
        actual = s.groebner([q.subs(axis, 1) for q in quadrics], *variables)
        target = s.groebner(generators, *variables)
        assert list(actual) == list(target)
        outside_charts.append(list(map(str, actual)))
    result = reconstruct(quadrics)
    assert result['kernel'].cols == dimension and result['SS_Pfaffian'] != 0
    fixture = {'name': name, 'quadrics': list(map(str, quadrics)),
               'kernel': [[str(value) for value in row]
                          for row in result['kernel'].tolist()],
               'free_rows': result['free_rows'],
               'SS_Pfaffian': s.sstr(s.factor(result['SS_Pfaffian'])),
               'bordered_constraints': list(map(s.sstr, result['bordered_constraints']))}
    path = ROOT / 'research_inputs' / (SLUG + '_' + name + '.json')
    path.write_text(json.dumps(fixture, indent=2) + '\n')
    rows.append({'name': name, 'signature': signature,
                 'full_cyclic_kernel_dimension': dimension,
                 'cyclic_constraint_rank': result['constraint_rank'],
                 'outside_line_charts': outside_charts,
                 'fixture': str(path.relative_to(ROOT)),
                 'fixture_sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
    print('PASS complete fixed-projection kernel:', name, dimension, flush=True)
assert len(set(EXPECTED_SIGNATURES)) == 5
report = {'status': 'PASS', 'scope': 'All six-dimensional rational normal-form '
          'quadratic projections with positive-dimensional projective base; '
          'five GL4 orbits and their full scalar-i cyclic kernels.',
          'proof_status': 'proof_written', 'audit_status': 'pending',
          'novelty_status': 'unsearched', 'models': rows,
          'limitations': ['Rank-six candidate equations are recorded but not solved.',
                         'No AS-regularity or algebra-isomorphism classification follows.',
                         'Global AS4 classification remains incomplete.']}
(ROOT / 'certificates' / (SLUG + '_certificate.json')).write_text(
    json.dumps(report, indent=2) + '\n')
print('PASS all five positive-dimensional c0 projection orbits and full kernels', flush=True)
