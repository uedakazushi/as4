"""Inventory all five c0 positive-base projections and audit active CAS bytes."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_positive_base_complete'
dependencies = ['line_projection_geometry', 'line_binary_ranktwo_excluded',
    'line_Q11_open_complete', 'line_Q11_boundary_excluded', 'line_Q11_complete',
    'line_Q10_candidate_reduction', 'line_Q10_complete', 'line_Q02_excluded', 'line_Q01_excluded']
certificates = {}; hashes = {}
def audit(value):
    if isinstance(value, dict):
        if 'script' in value and 'script_sha256' in value:
            actual = hashlib.sha256((ROOT/value['script']).read_bytes()).hexdigest()
            assert actual == value['script_sha256'], value['script']
            hashes[value['script']] = actual
        for child in value.values(): audit(child)
    elif isinstance(value, list):
        for child in value: audit(child)
for suffix in dependencies:
    path = ROOT/'certificates'/('scalar_quarter_zero_commutators_'+suffix+'_certificate.json')
    record = json.loads(path.read_text()); assert record['status'] == 'PASS'
    audit(record); certificates[suffix] = str(path.relative_to(ROOT))
assert len(hashes) == 21
rows = [
    {'projection': 'Q2', 'empty': True, 'proof': certificates['line_binary_ranktwo_excluded']},
    {'projection': 'Q10', 'empty': False, 'classes': 'Q_r for r(r-1)(r^2+1)!=0 modulo inversion,plus J,K', 'proof': certificates['line_Q10_complete']},
    {'projection': 'Q11', 'empty': False, 'classes': 'B0,B1', 'proof': certificates['line_Q11_complete']},
    {'projection': 'Q01', 'empty': True, 'proof': certificates['line_Q01_excluded']},
    {'projection': 'Q02', 'empty': True, 'proof': certificates['line_Q02_excluded']}]
assert len(rows) == 5 and sum(row['empty'] for row in rows) == 3
report = {'status': 'PASS', 'scope': 'All scalar +/-iI,zero actual commutators, '
          'positive-dimensional commutative projective base: all values, full coverage, '
          'within/between-family isomorphisms and all graded Aut.',
          'projection_count': 5, 'classified_count': 5, 'empty_count': 3,
          'nonempty_count': 2, 'projections': rows, 'dependencies': certificates,
          'active_CAS_input_hashes': hashes, 'proof_status': 'proof_written',
          'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Independent audits and novelty searches pending.',
                         'Lowlength/empty base and global AS4 classification remain incomplete.']}
text = json.dumps(report, indent=2)+'\n'
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(text)
(ROOT/'research/zero_commutators_positive_base_classification.json').write_text(text)
print('PASS all five c0 positive-base projections complete: 3 empty,2 nonempty,21 CAS bytehashes match')
