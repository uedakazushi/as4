#!/usr/bin/env python3
"""Replay the pinned parent proof without editing any expected hash.

The sole permitted compatibility migration reconstructs an old TeX input by
reversing equation-label renames in its current full proof. Mathematical input
bytes, native sources and original verifier checks remain pinned. A default
check verifies the receipt from a completed full run, not a new all-row replay.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity'
SPEC = 'research_inputs/'+SLUG+'.json'
OLD = 'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_RESONANT_THIRD_DEGREE40_OPEN.tex'
CURRENT = OLD[:-4]+'_UNIQUE_LABELS.tex'
RECEIPT = ROOT/'certificates/first_I_parent_dependency_replay.json'


def check_reflection():
    family_path = 'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'
    quadrics_path = 'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'
    family = json.loads((ROOT/family_path).read_text())
    parent_path = json.loads((ROOT/quadrics_path).read_text())['parent_six_input']
    parent = json.loads((ROOT/parent_path).read_text())
    x, y, t = s.symbols('x y t')
    def parse(text):
        return s.sympify(text.replace('^', '**'), locals={'x': x, 'y': y, 't': t})
    L = s.Matrix([[parse(a) for a in row] for row in family['linear_rows']])
    J = s.Matrix([[parse(a) for a in row] for row in parent['reflection_T']])
    M = s.Matrix([[0, 0, 2], [-x/3, -1, -2*y/3], [s.Rational(1, 2), 0, 0]])
    assert all(s.expand(a) == 0 for a in L.subs({x: y, y: x}, simultaneous=True)*J-M*L)
    # Z(y,x) uses 2*x, so its image under the preceding row identity is -Z.
    assert s.Matrix([[0, 3, 2*x]])*M == s.Matrix([[0, -3, -2*y]])
    return {'original_linear_reflection_entries': 36, 'Z_anti_invariance': True,
            'inputs': {p: digest((ROOT/p).read_bytes()) for p in (family_path, quadrics_path, parent_path)}}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def inputs():
    spec = json.loads((ROOT/SPEC).read_text())
    # This exact inverse rename must reproduce the old expected bytes. No
    # whitespace normalization or mathematical-content edits are permitted.
    old = (ROOT/CURRENT).read_bytes().replace(b'QBGIR40A', b'QBGIRX')
    assert digest(old) == spec['pinned_sha256'][OLD]
    assert (ROOT/OLD).read_bytes() == old, 'archived proof differs from the inverse label rename'
    hashes = {}
    for name, expected in spec['pinned_sha256'].items():
        value = (ROOT/name).read_bytes()
        assert digest(value) == expected, ('PIN_MISMATCH', name)
        hashes[name] = expected
    return spec, old, hashes


def collect(report_path):
    spec, old, hashes = inputs()
    report = json.loads(report_path.read_text())
    assert report['status'] == 'PASS_GEOMETRIC_GENERIC_DOUBLE_ROOT_ORIGINAL_THREE_LINEAR_NECESSITY'
    assert report['replay_mode'] == 'FRESH_COMPLETE_ALL494_TWO_TARGET_INTEGER_REPLAY'
    assert report['input_sha256'] == digest((ROOT/SPEC).read_bytes())
    assert report['pinned_files'] == len(hashes)
    assert report['fresh_original_source']['all_integer_coefficients'] == 628990
    assert report['fresh_all828_QQ_prefix']['exact_QQ_monomial_pivots'] == 828
    assert report['fresh_basis300_sha256'] == spec['basis300_sha256']
    assert report['fresh_specialized_matrix_sha256'] == spec['specialized_matrix_sha256']
    rows = report['all494_integer_row_proof']
    assert rows['status'] == 'PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
    assert rows['all_rows_checked'] == 494 and rows['targets'] == 2
    assert [a['target_key'] for a in rows['records']] == [1666, 1667]
    assert all(a['all_rows_checked'] == 494 for a in rows['records'])
    receipt = {'status': 'PASS_FULL_PARENT_REPLAY_IN_PINNED_BYTE_OVERLAY',
               'linear_reflection': check_reflection(),
               'spec_sha256': digest((ROOT/SPEC).read_bytes()),
               'current_proof_sha256': digest((ROOT/CURRENT).read_bytes()),
               'reconstructed_old_sha256': digest(old), 'pinned_inputs': hashes,
               'report': report,
               'scope': 'fresh source, exact 828-prefix, specialization, both fresh all494 integer row identities and old closed counterexamples',
               'limits': ['Current original wrapper causes the old entrypoint strict byte check to fail; expected pins have not been edited.',
                          'A pinned-byte overlay is used, with a verified inverse label rename of the current full proof.',
                          'No closed-curve L2 proof, AS sufficiency or full classification follows.']}
    RECEIPT.write_text(json.dumps(receipt, ensure_ascii=False, indent=2)+'\n')


def run(scratch):
    spec, old, hashes = inputs()
    overlay = scratch/'overlay'
    overlay.mkdir(parents=True, exist_ok=False)
    # Only sources and fixed inputs are mirrored. No Git history, environment,
    # caches or expected certificate bytes are changed in the real checkout.
    for directory in ('code', 'research_inputs', 'certificates', 'research/proofs', 'research/experiments'):
        for path in (ROOT/directory).rglob('*'):
            if not path.is_file() or '__pycache__' in path.parts:
                continue
            target = overlay/path.relative_to(ROOT)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to(path)
    path = overlay/OLD
    path.unlink()
    path.write_bytes(old)
    for name in ('code/verify_'+SLUG+'.py', 'code/first_I_double_cubic_generic_necessity.py'):
        path = overlay/name
        path.unlink()
        shutil.copy2(ROOT/name, path)
    output = overlay/('certificates/'+SLUG+'_certificate.json')
    assert str(output.relative_to(overlay)) not in hashes
    output.unlink(missing_ok=True)
    subprocess.run([sys.executable, str(overlay/('code/verify_'+SLUG+'.py')),
                    '--work-dir', str(scratch/'native'), '--threads', '3'],
                   cwd=ROOT, check=True, timeout=900)
    collect(output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', action='store_true')
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_parent_full_replay')
    parser.add_argument('--collect', type=Path)
    args = parser.parse_args()
    if args.run:
        args.scratch.mkdir(parents=True, exist_ok=True)
        run(args.scratch.resolve())
    elif args.collect:
        collect(args.collect)
    spec, old, hashes = inputs()
    saved = json.loads(RECEIPT.read_text())
    assert saved['status'] == 'PASS_FULL_PARENT_REPLAY_IN_PINNED_BYTE_OVERLAY'
    assert saved['pinned_inputs'] == hashes
    assert saved['spec_sha256'] == digest((ROOT/SPEC).read_bytes())
    assert saved['current_proof_sha256'] == digest((ROOT/CURRENT).read_bytes())
    assert saved['reconstructed_old_sha256'] == digest(old)
    assert saved['linear_reflection'] == check_reflection()
    print('PASS parent full-replay receipt and all pinned input hashes; default check does not rerun all494 rows')
