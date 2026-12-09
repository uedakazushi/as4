"""Entire canonical II x-line: original QQ identities, no exceptional roots."""
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path

from flint import fmpq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify_scalar_quarter_two_point_balanced_nondeg_form_II_x_line_squares as first
from scalar_quarter_native_pfaffians import native_pfaffians

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_II_x_line_complete'
start = time.monotonic()
ip = ROOT / 'research_inputs' / (SLUG + '.json.gz')
literal = json.loads(gzip.decompress(ip.read_bytes()))
assert hashlib.sha256((ROOT / literal['squares_dependency']).read_bytes()).hexdigest() == literal['squares_dependency_sha256']
kept = literal['kept']
assert kept == [0, 1, 2, 3, 4, 5, 7, 8, 9, 10]
native = native_pfaffians(first.N[:, kept], (first.z,), ())
assert native['unit_denominator_exponents'] == [0]
ctx = native['context']
g = ctx.gens()
P = native['SS']
assert P
labels = literal['target_quotient_coordinates']
assert labels == [[6, 0], [7, 1], [8, 0]]
assert len(literal['identities']) == 3
descriptors = literal['source_descriptors']
counts = []
for (coordinate, exponent), identity in zip(labels, literal['identities']):
    answer = ctx.constant(0)
    seen = set()
    for term in identity:
        index = term['source']
        assert isinstance(index, int) and 0 <= index < len(descriptors) and index not in seen
        seen.add(index)
        indices, j, power = descriptors[index]
        assert len(indices) == 8 and indices == sorted(set(indices))
        assert all(isinstance(i, int) and 0 <= i < 12 for i in indices)
        assert isinstance(j, int) and 0 <= j < 10
        assert isinstance(power, int) and 0 <= power <= 2
        coefficient = fmpq(term['coefficient'])
        assert coefficient
        answer += coefficient * native['pfaffian'](tuple(indices)) * g[j] * g[-1]**power
    assert answer == g[-1]**exponent * P * g[coordinate]**2
    counts.append(len(seen))
    print('PASS_ALL_PARAMETER_QUOTIENT_SQUARE', kept[coordinate], exponent, len(seen), flush=True)

# After full v6=v11=0, the quotient coordinates g6/g8 are full v7/v9.
# The first/third identities force those to vanish at every P-unit field point.
restricted = ctx.from_dict({mon: co for mon, co in P.to_dict().items() if mon[6] == mon[8] == 0})
assert restricted == g[7]*g[9]*(g[1]-2*g[4]-fmpq(3, 2)*g[9])
# The middle identity then forces full v8=0 whenever z!=0, so restricted P=0.
report = {
    'status': 'PASS_ENTIRE_FORM_II_X_LINE_CLASSIFICATION',
    'scope': 'ENTIRE Q=b²+bc+za², y=0. Every nonzero closed z has no P-unit rank6 cyclic candidate and no AS4 for either scalar Nakayama sign. z=0 is the previously proved unique AS4 class per sign with graded Aut Gm×mu3.',
    'input_sha256': hashlib.sha256(ip.read_bytes()).hexdigest(),
    'first_all_parameter_squares_replayed': True,
    'quotient_full_coordinates_forced_zero': [7, 9],
    'quotient_nonzero_parameter_square': 'z*P*v8²',
    'additional_QQ_identity_terms': counts,
    'P_on_v6_v7_v9_v11_zero': 'v8*v10*(v1-2*v4-3*v10/2)',
    'inverted_parameters_in_identities': [],
    'classification_cases': {'z_nonzero': 'NO_P_UNIT_RANK6_CANDIDATE',
                             'z_zero': 'PREVIOUS_FORM_II_BASE_THEOREM'},
    'base_classification_evidence': ['code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_base_complete.py',
                                    'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_BASE_COMPLETE.tex'],
    'CAS_required_for_this_replay': False,
    'finite_field_arithmetic_required_for_this_replay': False,
    'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
    'limitations': ['Only the canonical II line y=0 is classified here.',
                    'Nonzero-y ambient coverage, general corrections, other strata and global classification remain open.'],
    'elapsed_seconds_including_first_replay': time.monotonic()-first.start,
}
(ROOT / 'certificates' / (SLUG + '_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS_ENTIRE_FORM_II_X_LINE_ALL_NONZERO_EMPTY_BASE_UNIQUE', time.monotonic()-first.start, flush=True)
