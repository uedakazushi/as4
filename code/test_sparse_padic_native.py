#!/usr/bin/env python3
"""Exact known-solution and unselected-row rejection controls for native Dixon."""
import argparse
from fractions import Fraction
from pathlib import Path
import struct
import subprocess
import tempfile

from flint import fmpq, fmpz_poly
from export_first_I_sparse_padic import Exporter
from first_I_cyclotomic_field import CF
from first_I_cyclotomic_sparse_degree_lift import inverse, mul, sub


def write_input(path, corrupt):
    p, roots = 1009, (374, 634)
    path.mkdir()
    (path/'header.txt').write_text(f'{p} {roots[0]} {roots[1]} 3 2 1 1 4 10 6 1\n')
    (path/'selected_rows.bin').write_bytes(struct.pack('<II', 0, 1))
    entries = [(0, 0, 60, 30), (0, 1, 30, 0), (1, 0, 30, 0),
               (1, 1, 90, -30), (2, 0, 90, 30), (2, 1, 120, -30)]
    (path/'source.bin').write_bytes(b''.join(struct.pack('<IIqq', *a) for a in entries))
    (path/'rhs.bin').write_bytes(b''.join(struct.pack('<qq', *a) for a in
        [(-40, 31), (-159, 94), (-199+int(corrupt), 125)]))
    inverse, lower, upper, residual = [], [], [], []
    for w in roots:
        inv = pow((60+30*w) % p, -1, p)
        inverse.append(inv)
        lower.append(30*inv % p)
        upper.append(30*inv % p)
        residual.append((90-30*w-30*30*inv) % p)
    (path/'factors.bin').write_bytes(struct.pack('<IIQQ', 1, 1, *inverse)
        +struct.pack('<IQQ', 1, *lower)+struct.pack('<IQQ', 1, *upper))
    (path/'residual.bin').write_bytes(struct.pack('<IIQQ', 0, 0, *residual))


def export_control(path):
    """Exercise the real exporter's global denominator and inverse-pivot scaling."""
    matrix = [[(60, 30), (30, 0)], [(30, 0), (90, -30)], [(90, 30), (120, -30)]]
    rhs = [(-40, 31), (-159, 94), (-199, 125)]
    monomials = [(4, 0), (3, 1), (2, 2)]
    tocf = lambda c: CF(fmpz_poly([c[0]]), fmpz_poly([c[1]]), fmpz_poly([30]))
    columns = [{m: tocf(matrix[i][j]) for i, m in enumerate(monomials)} for j in range(2)]
    targets = [{m: tocf(rhs[i]) for i, m in enumerate(monomials)}]
    exp = Exporter(path)
    exp.bind(columns, targets, monomials, [CF(fmpz_poly([1])).encode()]*2,
             [(m, 0) for m in monomials], 2, 1, 0)
    assert exp.clear == 30
    qq = lambda c: (fmpq(c[0], 30), fmpq(c[1], 30))
    inv = inverse(qq(matrix[0][0]))
    upper = {1: mul(qq(matrix[0][1]), inv), 2: mul(qq(rhs[0]), inv)}
    exp.pivot(0, 0, inv, upper, [(i, qq(matrix[i][0])) for i in (1, 2)])
    row1 = {1: sub(qq(matrix[1][1]), mul(qq(matrix[1][0]), upper[1]))}
    exp.finish([{}, row1, {}], [1], [1], [0], [0])


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('executable', type=Path)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory(prefix='as4_padic_controls_') as name:
        root = Path(name)
        for corrupt in (False, True):
            path = root/('negative' if corrupt else 'positive')
            write_input(path, corrupt)
            result = subprocess.run([str(args.executable.resolve()), str(path)], capture_output=True,
                                    text=True, timeout=20)
            print(result.stdout, end='')
            if corrupt:
                assert result.returncode == 2 and not (path/'coordinates.tsv').exists(), result.stderr
            else:
                assert result.returncode == 0, result.stderr
                rows = [line.split() for line in (path/'coordinates.tsv').read_text().splitlines()]
                assert [(Fraction(a), Fraction(b)) for _, a, b in rows] == [
                    (Fraction(1, 2), Fraction(1, 3)), (Fraction(-2), Fraction(1, 5))]
        path = root/'actual_exporter'
        export_control(path)
        result = subprocess.run([str(args.executable.resolve()), str(path)], capture_output=True,
                                text=True, timeout=20)
        print(result.stdout, end='')
        assert result.returncode == 0, result.stderr
        rows = [line.split() for line in (path/'coordinates.tsv').read_text().splitlines()]
        assert [(Fraction(a), Fraction(b)) for _, a, b in rows] == [
            (Fraction(1, 2), Fraction(1, 3)), (Fraction(-2), Fraction(1, 5))]
    print('PASS_SPLIT_DIXON_KNOWN_SOLUTION_UNSELECTED_ROW_REJECTION_GLOBAL_SCALE')
