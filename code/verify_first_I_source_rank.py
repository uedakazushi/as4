#!/usr/bin/env python3
"""Check the four exact source relations and their completed replay receipt.

With --run, rebuild the normalized matrix directly from the pinned invariant
selected304 matrix and multiply all four relations in every one of its494 rows.
The default checks the literal, receipt and input hashes, not a new all-row run.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess

from flint import fmpz_mpoly_ctx, fmpz_mpoly
from first_I_double_cubic_generic_necessity import flint_flags

ROOT = Path(__file__).resolve().parents[1]
LITERAL = 'research_inputs/first_I_source_rank_relations.json.gz'
NATIVE = 'code/verify_first_I_source_rank.cpp'
RECEIPT = ROOT/'certificates/first_I_source_rank.json'
MATRIX_SHA = '71a40b443a7c72b920fcc21d500ed70e77484e29b5f6b412e01bb9c12f8d8b8f'
BASIS = ('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'
         'double_cubic_generic_three_linear_necessity_basis300.json')
PINNED = [LITERAL, NATIVE, BASIS, 'certificates/first_I_finite_linear_exceptions.json',
          'certificates/first_I_exception_length.json',
          'certificates/first_I_exception_minor.json',
          'certificates/first_I_parent_dependency_replay.json']


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def literal():
    data = json.loads(gzip.decompress((ROOT/LITERAL).read_bytes()))
    basis = json.loads((ROOT/BASIS).read_text())
    assert data['basis_source_keys'] == basis['source_keys']
    assert data['extra_source_keys'] == [1557, 1401, 1536, 1404]
    assert len(set(data['basis_source_keys']+data['extra_source_keys'])) == 304
    assert [r['extra_source_key'] for r in data['records']] == data['extra_source_keys']
    assert [int(r['H_scalar']) for r in data['records']] == [23040, 3840, 3840, 2880]
    assert all(len(r['basis_numerators']) == 300 for r in data['records'])
    context = fmpz_mpoly_ctx.get(('k', 'tau'))
    k, tau = context.gens()
    denominator = json.loads((ROOT/'certificates/first_I_finite_linear_exceptions.json').read_text())
    D = fmpz_mpoly(denominator['D'], context)
    assert fmpz_mpoly(data['H'], context) == k*(k+2)*(2*k+1)*tau*(tau-4)**2*D
    return data


def write_witness(data, path):
    with path.open('w') as f:
        f.write(data['H']+'\n')
        for record in data['records']:
            f.write(f"{record['extra_source_key']} {record['H_scalar']}\n")
            for key, polynomial in zip(data['basis_source_keys'], record['basis_numerators']):
                f.write(f'{key} {polynomial}\n')


def negative_control(matrix, binary, witness, scratch):
    """Change just one coefficient in a row outside all300 old minor rows."""
    data = bytearray(matrix.read_bytes())
    old_minor = set(json.loads((ROOT/BASIS).read_text())['minor_rows'])
    pos = 16
    keys = struct.unpack_from('<306I', data, pos)
    pos += 306*4+304*8
    selected = None
    for key in keys:
        cells, = struct.unpack_from('<I', data, pos)
        pos += 4
        for _ in range(cells):
            word, count = struct.unpack_from('<QI', data, pos)
            pos += 12
            for _ in range(count):
                exponent, length = struct.unpack_from('<II', data, pos)
                pos += 8
                if selected is None and key == 296 and word not in old_minor:
                    value = int(data[pos:pos+length])
                    changed = value+1
                    if not changed or len(str(changed)) != length:
                        changed = value-1
                    assert changed and len(str(changed)) == length
                    data[pos:pos+length] = str(changed).encode()
                    selected = {'source_key': key, 'row_word': word, 'packed_exponent': exponent,
                                'old_coefficient': str(value), 'new_coefficient': str(changed),
                                'outside_all_300_old_minor_rows': True}
                pos += length
    assert selected is not None and pos == len(data)
    altered = scratch/'negative_source.bin'
    altered.write_bytes(data)
    log = scratch/'negative.txt'
    with log.open('w') as f:
        result = subprocess.run([str(binary), str(altered), str(witness),
                                 str(scratch/'negative_report.json'), '4'],
                                stdout=f, stderr=subprocess.STDOUT, check=False, timeout=600)
    text = log.read_text()
    assert result.returncode != 0
    marker = f"exact relation failed row={selected['row_word']} "
    assert marker in text, text[-2000:]
    selected.update(status='REJECTED_BY_EXACT_UNSELECTED_ROW_RELATION',
                    returncode=result.returncode, diagnostic=text[text.index(marker):].strip())
    assert sha(matrix) == MATRIX_SHA
    return selected


def collect(report, control):
    assert report['status'] == 'PASS_FOUR_EXACT_QQ_K_TAU_SOURCE_RELATIONS'
    assert (report['source_columns'], report['rows'], report['relations'],
            report['all_rows_checked_each_relation']) == (304, 494, 4, 494)
    data = literal()
    assert set(report['column_keys']) == set(data['basis_source_keys']+data['extra_source_keys'])
    assert len(report['normalizers']) == 304
    assert control['status'] == 'REJECTED_BY_EXACT_UNSELECTED_ROW_RELATION'
    receipt = {'status': 'PASS_EXACT_SOURCE_RANK_300_AND_EXCEPTION_EXTENSION_INPUTS',
               'source_matrix_sha256': MATRIX_SHA,
               'pinned_inputs': {p: sha(ROOT/p) for p in PINNED},
               'exact_all_row_replay': report, 'negative_control': control,
               'logical_use': 'Four independent generic source relations; rank300 extension with the existing unit300 minor.',
               'limits': ['Rank constancy is concluded on the exception field using its nonzero minor.',
                          'No all-closed curve L2 necessity, AS sufficiency or full classification.']}
    RECEIPT.write_text(json.dumps(receipt, ensure_ascii=False, indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', action='store_true')
    parser.add_argument('--matrix', type=Path)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_source_rank')
    parser.add_argument('--collect', type=Path)
    parser.add_argument('--control', type=Path)
    args = parser.parse_args()
    data = literal()
    matrix = args.matrix
    if matrix is None:
        for name in ('work/first_I_parent_full_replay/native/fresh_selected304.bin',
                     'work/curve_L2/parent_full_replay/fresh_selected304.bin'):
            if (ROOT/name).is_file():
                matrix = ROOT/name
                break
    if args.run:
        assert matrix is not None, 'Regenerate matrix with verify_first_I_parent_replay.py --run.'
        assert sha(matrix) == MATRIX_SHA
        args.scratch.mkdir(parents=True, exist_ok=True)
        binary = args.scratch/'verify_source_rank'
        subprocess.run(['g++', '-std=c++17', '-O3', '-fopenmp', str(ROOT/NATIVE),
                        *flint_flags(ROOT), '-o', str(binary)], check=True)
        witness = args.scratch/'witness.txt'
        write_witness(data, witness)
        output = args.scratch/'report.json'
        with (args.scratch/'positive.txt').open('w') as f:
            subprocess.run([str(binary), str(matrix), str(witness), str(output), '4'],
                           stdout=f, stderr=subprocess.STDOUT, check=True, timeout=600)
        control = negative_control(matrix, binary, witness, args.scratch)
        collect(json.loads(output.read_text()), control)
    elif args.collect:
        assert args.control
        collect(json.loads(args.collect.read_text()), json.loads(args.control.read_text()))
    receipt = json.loads(RECEIPT.read_text())
    assert receipt['status'] == 'PASS_EXACT_SOURCE_RANK_300_AND_EXCEPTION_EXTENSION_INPUTS'
    assert receipt['pinned_inputs'] == {p: sha(ROOT/p) for p in PINNED}
    assert receipt['source_matrix_sha256'] == MATRIX_SHA
    assert receipt['exact_all_row_replay']['all_rows_checked_each_relation'] == 494
    if matrix is not None:
        assert sha(matrix) == MATRIX_SHA
    print('PASS four-relation literal, full494-row replay receipt, negative control and all pins; default does not rerun all494 rows')


if __name__ == '__main__':
    main()
