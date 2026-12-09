"""Entire one-point square-diagonal projection: exactly the Sklyanin Ore family."""
import hashlib
import json
from itertools import combinations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_multivariate_hilbert import hilbert

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_onepoint_monomial_complete'
family_path = ROOT/'certificates/scalar_quarter_onepoint_sklyanin_ore_family_certificate.json'
family = json.loads(family_path.read_text()); assert family['status'] == 'PASS'
a, b, c, d = Y
quadrics = [a*b, a*c, a*d, b*b, c*c, d*d]
D = reconstruct(quadrics); v = D['symbols']
assert D['kernel'].cols == 13
targets = [v[j] for j in (0, 1, 3, 4, 5, 6, 8, 10, 11)]
record = necessary_chart(D, {}, targets, 'all_rank_six', SLUG,
    'ONEPOINT_MONOMIAL_COMPLETE_EXACT_PASS', timeout=90)
zero = {var: 0 for var in targets}
assert s.factor(D['SS_Pfaffian'].subs(zero)) == -v[2]*v[9]*v[12]
assert all(s.expand(p.subs(zero)) == 0 for p in D['bordered_constraints'])
# The excluded s=0 boundary has a parameter-independent relation space.
values = {2: v[2], 9: v[9], 12: v[12]}; C = s.zeros(12)
for co, (j, k) in zip(D['kernel']*s.Matrix([values.get(j, 0) for j in range(13)]), combinations(range(12), 2)):
    C[j, k], C[k, j] = co, -co
Wbad = (D['frame']*C*D['frame'].T).applyfunc(s.expand)
Rbad = s.zeros(16, 6)
for col, j in enumerate((1, 2, 3)):
    Rbad[4*j, col] = 1; Rbad[j, col] = s.I; Rbad[5*j, col+3] = 1
rows = [4, 8, 12, 5, 10, 15]
assert Rbad[rows, :].det() == 1
assert (Wbad-Rbad*Wbad[rows, :]).applyfunc(s.expand) == s.zeros(16)
K = s.QQ_I
relations = [[(j, k, K.from_sympy(Rbad[4*j+k, col])) for j, k in product(range(4), repeat=2)
              if Rbad[4*j+k, col] != 0] for col in range(6)]
dimensions, stages = hilbert(relations, K, 3)
assert dimensions == [1, 4, 10, 22]
# Complete base scheme: one reduced point, not merely a set-theoretic sample.
for axis in Y:
    variables = [x for x in Y if x != axis]
    actual = s.groebner([q.subs(axis, 1) for q in quadrics], *variables)
    expected = s.groebner([b, c, d] if axis == a else [1], *variables)
    assert list(actual) == list(expected)
characters = s.Matrix([[2, -1, -1], [-1, 2, -1], [-1, -1, 2]])
assert characters.rank() == 2 and characters*s.ones(3, 1) == s.zeros(3, 1)
report = {'status': 'PASS', 'scope': 'Entire scalar +/-i,c0 one-point projection '
          'U=<ab,ac,ad,b^2,c^2,d^2>. Every regular algebra is A_z,z!=0, '
          'with complete isomorphism z^6 and full Heisenberg Aut from the family theorem.',
          'exact_necessary_QQ_replay': record,
          'necessary_vanishing_indices': [0, 1, 3, 4, 5, 6, 8, 10, 11],
          'remaining_SS_Pfaffian': '-v2*v9*v12', 'additional_regularity_condition': 'v7!=0',
          'v7zero_boundary': {'dimensions': dimensions, 'stages': stages},
          'parameter_invariant': 'z^6=-(v2*v9*v12)^2/v7^6',
          'diagonal_characters': [[int(x) for x in row] for row in characters.tolist()],
          'family_certificate': str(family_path.relative_to(ROOT)),
          'family_certificate_sha256': hashlib.sha256(family_path.read_bytes()).hexdigest(),
          'full_isomorphism_condition': family['full_isomorphism_condition'],
          'full_Aut_group': family['full_Aut_group'],
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Other one-point projections, two-point/empty bases, independent audit and global AS4 classification remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS entire one-point square-diagonal projection: A_z,z!=0,full z^6 iso/Heisenberg Aut', flush=True)
