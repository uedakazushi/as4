"""Exclude the whole full-binary/mixed-rank-two line projection over Q."""
import json
from itertools import combinations
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y
from scalar_quarter_fixed_projection_cas import necessary_chart

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_Q02_excluded'
a, b, c, d = Y
D = reconstruct([a*a, a*b, b*b, a*c-b*d, a*d, b*c])
v = D['symbols']; C = s.zeros(12)
for co, (j, k) in zip(D['kernel']*s.Matrix(v), combinations(range(12), 2)):
    C[j, k], C[k, j] = co, -co
assert list(C[:6, 11]) == [v[7], v[14], v[17], 0, 0, 0]
A, B, E, F = s.symbols('A B E F'); M = s.Matrix([[A, B], [E, F]])
P = s.diag(M, M.inv().T); Z = D['frame']; rows = Z.T.rref()[1]
inverse = Z[list(rows), :].inv()
L = s.Matrix(12, 16, lambda j, k: inverse[j, rows.index(k)] if k in rows else 0)
T = (L*s.kronecker_product(P, P)*Z).applyfunc(s.cancel)
assert (s.kronecker_product(P, P)*Z-Z*T).applyfunc(s.cancel) == s.zeros(16, 12)
# Every GL2 on the binary form is allowed, with the linked inverse transpose
# on c,d. Binary rank one/two therefore covers all nonzero fronts.
records = []
for name, substitutions in [('rankone_aa', {7: 1, 14: 0, 17: 0}),
                             ('ranktwo_ab', {7: 0, 14: 1, 17: 0})]:
    records.append(necessary_chart(D, substitutions, [], name, SLUG,
                   'Q02_ENTIRE_PROJECTION_EXCLUSION_PASS', unit=True))
report = {'status': 'PASS', 'scope': 'Entire Q02 c0 scalar +/-i projection '
          'U=<a^2,ab,b^2,ac-bd,ad,bc> is empty for AS4.',
          'full_kernel_dimension': 18, 'full_front': ['v7', 'v14', 'v17'],
          'coverage': 'Zero front gives a free two-generator quotient. Every '
          'nonzero binary form has rank one or two; arbitrary GL2 is realized '
          'by P=diag(M,M^-T), hence the two primitive unit charts are exhaustive.',
          'exact_QQ_unit_replays': records,
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Q01, lowlength/empty base, independent audit and global AS4 classification remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS entire Q02 line projection excluded: full GL2 coverage and two primitive QQ units', flush=True)
