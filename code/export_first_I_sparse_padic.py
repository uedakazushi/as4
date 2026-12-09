#!/usr/bin/env python3
"""Export an original small-integer minor and modular sparse LU data.

Discovery only. Neither modular rank nor this export proves A0 necessity.
The native solver must reconstruct and verify all original coefficient rows.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import struct
import time

from first_I_cyclotomic_sparse_degree_lift import lift, mul


class Exporter:
    def __init__(self, output, prime=1073741719):
        self.output = output
        output.mkdir(parents=True, exist_ok=True)
        assert prime == 1073741719
        self.p = prime
        self.roots = (pow(6, (prime-1)//3, prime), pow(6, 2*(prime-1)//3, prime))
        assert all((w*w+w+1) % prime == 0 for w in self.roots)
        assert self.roots[0] != self.roots[1]
        self.inverses = {}
        self.records = []
        self.started = time.monotonic()

    def residues(self, coefficient):
        values = []
        for q in coefficient:
            den = int(q.denominator) % self.p
            assert den, 'bad modular denominator; no proof output'
            if den not in self.inverses:
                self.inverses[den] = pow(den, -1, self.p)
            values.append(int(q.numerator) % self.p*self.inverses[den] % self.p)
        u, v = values
        return tuple((u+w*v) % self.p for w in self.roots)

    def bind(self, columns, targets, monomials, factors, keys, nc, nt, degree):
        assert nt == 1 and len(keys) <= 20000 and nc <= 15000
        self.columns, self.targets, self.keys = columns, targets, keys
        self.factors, self.degree, self.nc = factors, degree, nc
        self.clear = math.lcm(*(int(c.d[0]) for poly in columns+targets for c in poly.values()))
        self.inverse_clear = pow(self.clear, -1, self.p)

    def pivot(self, row, column, inverse, upper, lower):
        inv = self.residues(inverse)
        inv = tuple(x*self.inverse_clear % self.p for x in inv)
        self.records.append((row, column, inv,
                             [(h, self.residues(mul(c, inverse))) for h, c in lower],
                             [(j, self.residues(c)) for j, c in upper.items() if j < self.nc]))

    def finish(self, rows, remaining_rows, remaining_columns, chosen_rows, chosen_columns):
        residual_n = len(chosen_rows)
        assert 0 < residual_n <= 6000
        selected_rows = [r[0] for r in self.records]+[remaining_rows[i] for i in chosen_rows]
        selected_cols = [r[1] for r in self.records]+[remaining_columns[j] for j in chosen_columns]
        nr, rank = len(self.keys), len(selected_cols)
        assert len(selected_rows) == rank and len(set(selected_rows)) == rank
        assert len(set(selected_cols)) == rank
        row_pos = {r: i for i, r in enumerate(selected_rows)}
        col_pos = {j: i for i, j in enumerate(selected_cols)}
        with (self.output/'selected_rows.bin').open('wb') as out:
            out.write(struct.pack('<'+'I'*rank, *selected_rows))
        with (self.output/'factors.bin').open('wb') as out:
            for h, (_, _, inv, lower, upper) in enumerate(self.records):
                lo = [(row_pos[i], a) for i, a in lower if i in row_pos]
                up = [(col_pos[j], a) for j, a in upper if j in col_pos]
                assert all(i > h for i, _ in lo) and all(j > h for j, _ in up)
                out.write(struct.pack('<IIQQ', len(lo), len(up), *inv))
                for i, a in lo+up:
                    out.write(struct.pack('<IQQ', i, *a))
        pivot_n = len(self.records)
        residual_count = 0
        with (self.output/'residual.bin').open('wb') as out:
            for h, ri in enumerate(chosen_rows):
                for j, c in rows[remaining_rows[ri]].items():
                    k = col_pos.get(j)
                    if k is not None and k >= pivot_n:
                        v = tuple(a*self.clear % self.p for a in self.residues(c))
                        if any(v):
                            out.write(struct.pack('<IIQQ', h, k-pivot_n, *v))
                            residual_count += 1
        key_pos = {key: i for i, key in enumerate(self.keys)}
        row_l1, rhs, nnz, max_coef = [0]*nr, [[0, 0] for _ in range(nr)], 0, 0
        with (self.output/'source.bin').open('wb') as out:
            for k, var_id in enumerate(selected_cols):
                source_i, shift = divmod(var_id, self.degree+1)
                for m, c in self.columns[source_i].items():
                    scale = self.clear//int(c.d[0])
                    for d in range(max(len(c.u), len(c.v))):
                        u, v = int(c.u[d])*scale, int(c.v[d])*scale
                        if u or v:
                            i = key_pos[m, d+shift]
                            assert max(abs(u), abs(v)) < 2**60
                            out.write(struct.pack('<IIqq', i, k, u, v))
                            row_l1[i] += abs(u)+2*abs(v)
                            max_coef = max(max_coef, abs(u), abs(v))
                            nnz += 1
        for m, c in self.targets[0].items():
            scale = self.clear//int(c.d[0])
            for d in range(max(len(c.u), len(c.v))):
                if c.u[d] or c.v[d]:
                    rhs[key_pos[m, d]] = [int(c.u[d])*scale, int(c.v[d])*scale]
        with (self.output/'rhs.bin').open('wb') as out:
            for u, v in rhs:
                assert max(abs(u), abs(v)) < 2**60
                out.write(struct.pack('<qq', u, v))
        max_rhs = max(abs(a) for pair in rhs for a in pair)
        safe_bound = max_rhs+(self.p+2)*max(row_l1)
        assert safe_bound < 2**125 and nnz <= 3000000
        metadata = {'status': 'DISCOVERY_ONLY_FIXED_INTEGER_MINOR', 'prime': self.p,
                    'omega_roots': self.roots, 'full_rows': nr, 'rank': rank,
                    'sparse_pivots': pivot_n, 'residual_dimension': residual_n,
                    'selected_columns': selected_cols, 'selected_rows': selected_rows,
                    'degree_bound': self.degree, 'target_unit': 'tau^2*(tau-4)^2',
                    'source_units': self.factors, 'global_clear': self.clear,
                    'max_coefficient_bits': max_coef.bit_length(),
                    'signed128_bound_bits': safe_bound.bit_length(),
                    'elapsed_seconds': time.monotonic()-self.started}
        metadata['input_hashes'] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                    for p in self.output.glob('*.bin')}
        (self.output/'metadata.json').write_text(json.dumps(metadata, separators=(',', ':')))
        # Last file marks a complete native input. Fixed finite discovery budgets.
        (self.output/'header.txt').write_text(' '.join(map(str, [self.p, *self.roots, nr,
            rank, pivot_n, residual_n, 1024, 1200, nnz, residual_count]))+'\n')
        print('EXPORTED_INTEGER_MINOR', rank, residual_n, nnz, metadata['signed128_bound_bits'], flush=True)
        return metadata


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    lift(args.scratch.resolve(), 19, 450, 65536, 64, True, Exporter(args.output.resolve()))
