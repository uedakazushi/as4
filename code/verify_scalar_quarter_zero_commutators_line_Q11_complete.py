"""Assemble the whole Q11 projection and audit active exact CAS input hashes."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_Q11_complete'
deps = ['scalar_quarter_zero_commutators_line_projection_geometry',
        'scalar_quarter_zero_commutators_line_Q11_open_complete',
        'scalar_quarter_zero_commutators_line_Q11_boundary_excluded']
records = {}; hashes = {}
def audit(value):
    if isinstance(value, dict):
        if 'script' in value and 'script_sha256' in value:
            path = ROOT/value['script']
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            assert digest == value['script_sha256'], str(path)
            hashes[value['script']] = digest
        for child in value.values(): audit(child)
    elif isinstance(value, list):
        for child in value: audit(child)
for name in deps:
    path = ROOT/'certificates'/(name+'_certificate.json')
    record = json.loads(path.read_text()); assert record['status'] == 'PASS'
    audit(record)
    records[name] = {'certificate': str(path.relative_to(ROOT)),
                     'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
assert len(hashes) == 3
report = {'status': 'PASS', 'scope': 'Entire scalar +/-iI,c0 Q11 line projection: '
          'exactly two regular graded isomorphism classes per Nakayama sign, '
          'with complete existence, boundary exclusion, isomorphisms and Aut.',
          'classes': ['B0', 'B1'], 'dependencies': records,
          'active_CAS_input_hashes': hashes,
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Three other line projections, lowlength/empty base and global goal remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS whole Q11 projection: two PBW classes, full iso/Aut, all boundary excluded, three CAS hashes match')
