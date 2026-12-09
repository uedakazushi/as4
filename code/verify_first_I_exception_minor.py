#!/usr/bin/env python3
"""Independently replay the explicit exception-field 300-minor over F1009^2.

Reads the source-bound selected304 matrix, not the C++ finder's elimination
trace. The written number-field argument promotes nonzero residue to a unit
at every geometric exception coefficient. No rank upper bound is tested.
"""
import argparse
import hashlib
import json
from pathlib import Path
import struct
from flint import nmod_mat

ROOT = Path(__file__).resolve().parents[1]
P = 1009


def mul(x, y):
    return ((x[0]*y[0]-x[1]*y[1]) % P,
            (x[0]*y[1]+x[1]*y[0]-138*x[1]*y[1]) % P)


def inv(x):
    norm = (x[0]*x[0]-138*x[0]*x[1]+x[1]*x[1]) % P
    assert norm
    d = pow(norm, -1, P)
    return ((x[0]-138*x[1])*d % P, -x[1]*d % P)


def verify(path):
    certificate = json.loads((ROOT/'certificates/first_I_exception_minor.json').read_text())
    field = ROOT/'certificates/first_I_exception_length.json'
    assert hashlib.sha256(field.read_bytes()).hexdigest() == certificate['field_certificate_sha256']
    field_data = json.loads(field.read_text())
    assert field_data['number_field_degrees']['Q_tau_kappa'] == 2368
    assert certificate['prime'] == P and pow(878, 504, P) == P-1
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == certificate['source_matrix_sha256']
    position = 0
    def u32():
        nonlocal position
        answer, = struct.unpack_from('<I', data, position)
        position += 4
        return answer
    def u64():
        nonlocal position
        answer, = struct.unpack_from('<Q', data, position)
        position += 8
        return answer
    assert (u32(), u32(), u32(), u32()) == (0x41533447, 304, 494, 2)
    keys = [u32() for _ in range(306)]
    assert len(set(keys)) == 306
    for _ in range(304):
        u64()
    row_index = {word: i for i, word in enumerate(certificate['row_words'])}
    column_index = {key: i for i, key in enumerate(certificate['source_keys'])}
    assert len(row_index) == len(column_index) == 300
    assert set(column_index) <= set(keys[:304])
    k = (0, 1)
    ik = inv(k)
    ss = mul(mul((2, 1), (1, 2)), ik)
    qq = mul(mul(mul((2, 1), (2, 1)), (2, 1)), ik)
    sp, qp, tp = [(1, 0)], [(1, 0)], [(1, 0)]
    for _ in range(255):
        sp.append(mul(sp[-1], ss))
        qp.append(mul(qp[-1], qq))
        tp.append(mul(tp[-1], (43, 0)))
    cache = {}
    block = nmod_mat(600, 600, P)
    seen = set()
    for key in keys:
        cells = u32()
        col = column_index.get(key)
        for _ in range(cells):
            word, terms = u64(), u32()
            row = row_index.get(word)
            use = row is not None and col is not None
            a = b = 0
            for _ in range(terms):
                exponent, length = u32(), u32()
                if use:
                    assert exponent >> 24 == 0
                    if exponent not in cache:
                        cache[exponent] = mul(mul(sp[exponent & 255], qp[(exponent >> 8) & 255]), tp[exponent >> 16])
                    coefficient = int(data[position:position+length]) % P
                    value = cache[exponent]
                    a = (a+coefficient*value[0]) % P
                    b = (b+coefficient*value[1]) % P
                position += length
            if use:
                assert (row, col) not in seen
                seen.add((row, col))
                block[2*row, 2*col] = a
                block[2*row, 2*col+1] = -b
                block[2*row+1, 2*col] = b
                block[2*row+1, 2*col+1] = a-138*b
    assert position == len(data)
    determinant = int(block.det())
    assert determinant == certificate['norm_determinant'] == 536
    print('PASS selected300 minor independently replayed; residue norm=536; no rank upper bound asserted')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matrix', type=Path)
    args = parser.parse_args()
    paths = ([args.matrix] if args.matrix else [ROOT/'work/curve_L2/parent_full_replay/fresh_selected304.bin',
                                               ROOT/'work/first_I_parent_full_replay/native/fresh_selected304.bin'])
    path = next((p for p in paths if p.is_file()), None)
    if path is None:
        raise SystemExit('Missing regenerable selected304 matrix. Run code/verify_first_I_parent_replay.py --run, or pass --matrix PATH.')
    verify(path)
