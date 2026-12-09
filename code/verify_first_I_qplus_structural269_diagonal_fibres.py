#!/usr/bin/env python3
"""Two exact n-slices on s=r give coprime parameter obstructions for every r."""
import hashlib
import math
from functools import lru_cache

from flint import nmod_poly
from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_structural269_joint_length import BASE, CERT, OLD_SHA, COVER_SHA
from verify_first_I_qplus_structural269_no_fixed_r_surface import (
    ZERO, R, ELL, PRIME, KAPPA, physical_matrix, determinant,
)


def diagonal_source(source):
    result = []
    for row in source:
        entries = []
        for q in row:
            terms = [([a, 0, b + c, j, k], v) for (a, b, c, j, k), v in q['real']]
            entries.append(dict(q, real=terms))
        result.append(entries)
    return result


def joint_degree_bound(source, rows):
    weights = [[max((m[0] + m[3] for m, _ in q['real']), default=-1000) for q in source[i]] for i in rows]

    @lru_cache(None)
    def best(mask):
        i = mask.bit_count()
        if i == 9:
            return 0
        return max(w + best(mask | (1 << j)) for j, w in enumerate(weights[i]) if not mask & (1 << j))
    return best(0)


def normalized(diagonal, row_sets, n):
    matrix = physical_matrix(diagonal, n, 1)
    J = ELL**2 + (R + 1) * (n - 3) * ELL + R * n**2 - (R**2 + 4 * R + 1) * n + 3 * (R**2 + R + 1)
    pair = []
    for rows, exponent, expected in zip(row_sets, (33, 32), (11, 12), strict=True):
        divisor = R**24 * (R - 1)**exponent * (R + 1)**8 * ELL**4 * J**2
        x, y = determinant(matrix, rows)
        assert not x % divisor and not y % divisor
        a, b = x // divisor, y // divisor
        content = a.content().gcd(b.content())
        a, b = a // content, b // content
        assert a.degrees() == b.degrees() == (expected, 6)
        pair.append((a, b))
    return pair


def slice_residual(pair):
    # The formal degree-(6,6) resultant has degree <=12 in the coefficient parameter z.
    va, vb = ZERO, ZERO
    for z in range(13):
        a, b = (x + z*y for x, y in pair)
        assert a.degrees()[1] == b.degrees()[1] == 6
        val = a.resultant(b, 1)
        assert val.degrees() == (96, 0)
        wa, wb = 1, 0
        for j in range(13):
            if j != z:
                wa, wb = -j*wa + wb, wa - (j + 2)*wb
        scale = (-1)**(12-z) * math.comb(12, z)
        va += val * (scale * wa)
        vb += val * (scale * wb)
    divisor = math.factorial(12) * R**3 * (R+1)
    assert not va % divisor and not vb % divisor
    a, b = va // divisor, vb // divisor
    co = a.to_dict()
    for e, v in b.to_dict().items():
        co[e] = co.get(e, 0) + KAPPA*v
    h = nmod_poly([int(co.get((i, 0), 0)) % PRIME for i in range(93)], PRIME)
    assert h.degree() == 92
    return h


def main():
    for path, sha in ((BASE, OLD_SHA), (CERT, COVER_SHA)):
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == sha
    source = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    physical = source['actual_original_physical_closed_Q']
    rows = [rec['rows'] for rec in archive(CERT)['leading_records']]
    assert all(joint_degree_bound(physical, I) == 16 for I in rows)
    diagonal = diagonal_source(physical)
    a, b = (slice_residual(normalized(diagonal, rows, n)) for n in (7, 17))
    assert a.gcd(b).degree() == 0
    result = int(a.resultant(b))
    assert result == 10275
    print(f'PASS diagonal exact resultant degrees 96, exact boundary r^3(r+1), residual resultant {result} modulo {PRIME}')


if __name__ == '__main__':
    main()
