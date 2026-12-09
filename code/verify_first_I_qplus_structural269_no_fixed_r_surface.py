#!/usr/bin/env python3
"""Exclude a constant-r surface by two exact slices of the original monic cover."""
import hashlib
import math
from functools import lru_cache

from flint import fmpq, fmpz_mpoly_ctx, fmpz_poly, nmod_mat

from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_structural269_joint_length import BASE, CERT, OLD_SHA, COVER_SHA


CTX = fmpz_mpoly_ctx.get(('r', 'ell'))
R, ELL = CTX.gens()
ZERO, ONE = CTX.constant(0), CTX.constant(1)
PRIME, KAPPA = 65537, 4079
DEGREES = (17, 16, 15, 14, 13, 11, 9, 7, 5)


def physical_matrix(source, n, s):
    # Clearing row content and scalar denominators at a fixed (n,s) preserves the row.
    out = []
    for row in source:
        den = math.lcm(*(int(fmpq(c).q) for q in row for _, c in q['real']))
        content = 0
        entries = []
        for q in row:
            assert q['den'] == [[[0, 0, 0, 0, 0], '1']] and not q['imag']
            coeffs = [{}, {}]
            for (a, b, i, j, k), val in q['real']:
                h = coeffs[k]
                h[i, j] = h.get((i, j), 0) + int(fmpq(val) * den) * n**a * s**b
            entries.append(coeffs)
            for h in coeffs:
                content = math.gcd(content, *h.values())
        assert den > 0 and content > 0
        out.append([tuple(CTX.from_dict({m: c // content for m, c in h.items()})
                          for h in pair) for pair in entries])
    return out


def determinant(matrix, row_ids):
    # Coefficients are stored as a+b*k, with k^2=1-2k.
    old = {0: (ONE, ZERO)}
    for i in row_ids:
        new = {}
        for mask, (a, b) in old.items():
            for j, (c, d) in enumerate(matrix[i]):
                if mask & (1 << j) or not (c or d):
                    continue
                target = mask | (1 << j)
                sign = -1 if (mask >> j).bit_count() % 2 else 1
                t, u = new.get(target, (ZERO, ZERO))
                bd = b * d
                new[target] = (t + sign * (a * c + bd), u + sign * (a * d + b * c - 2 * bd))
        old = new
    return old[511]


def slice_polynomials(source, row_sets, n, s):
    matrix = physical_matrix(source, n, s)
    J = ELL**2 + (R + 1) * (n - 3) * ELL + R * n**2 - (R**2 + 4 * R + 1) * n + 3 * (R**2 + R + 1)
    divisor = R**9 * ELL**2 * J**2
    result = []
    for ids in row_sets:
        pair = determinant(matrix, ids)
        assert all(not h % divisor for h in pair)
        a, b = (h // divisor for h in pair)
        content = a.content().gcd(b.content())
        a, b = a // content, b // content
        data = [h.to_dict() for h in (a, b)]
        assert all(set(j for _, j in dd) == set(range(9)) for dd in data)
        assert tuple(max(i for dd in data for i, v in dd if v == j) for j in range(9)) == DEGREES
        result.append([[fmpz_poly([dd.get((i, j), 0) for i in range(18)]) for j in range(9)]
                       for dd in data])
    return result


@lru_cache(None)
def determinant_degree(mask):
    row = mask.bit_count()
    if row == 16:
        return 0
    return max((w + determinant_degree(mask | (1 << col))
                for j, w in enumerate(DEGREES)
                if not mask & (1 << (col := j + row % 8))), default=-10000)


def field_interpolation_weights():
    # The weights give 16! times Lagrange evaluation of a degree <=16 polynomial at k.
    weights = []
    for z in range(17):
        a, b = 1, 0
        for j in range(17):
            if j != z:
                a, b = -j * a + b, a - (j + 2) * b
        c = (-1)**(16 - z) * math.comb(16, z)
        weights.append((c * a, c * b))
    return weights


def resultant_samples(polys):
    weights = field_interpolation_weights()
    factorial = math.factorial(16)
    values = []
    for r in range(2, 195):
        evaluated = [[[p(r) for p in side] for side in pair] for pair in polys]
        va = vb = 0
        for z, (x, y) in enumerate(weights):
            f, g = (fmpz_poly([a + z * b for a, b in zip(u, v)]) for u, v in evaluated)
            assert f.degree() == g.degree() == 8
            d = f.resultant(g)
            va += x * d
            vb += y * d
        assert va % factorial == vb % factorial == 0
        values.append((va // factorial, vb // factorial))
    return values


def zero_jets(data, center, order):
    # Reconstruct only the indicated Taylor jet, retaining both integer k components.
    x = fmpz_poly([0, 1])
    factorial = 1
    factor = fmpz_poly([1])
    p, q = fmpz_poly([]), fmpz_poly([])
    a, b = (list(col) for col in zip(*data))
    for j in range(len(data)):
        assert a[0] % factorial == b[0] % factorial == 0
        p += (a[0] // factorial) * factor
        q += (b[0] // factorial) * factor
        a = [v - u for u, v in zip(a, a[1:])]
        b = [v - u for u, v in zip(b, b[1:])]
        factorial *= j + 1
        factor = (factor * (x + center - 2 - j)).truncate(order)
    assert not p and not q


def residual_values(data):
    values = [((int(a) + KAPPA * int(b)) * pow(pow(x, 25, PRIME) * pow(x-1, 4, PRIME), -1, PRIME)) % PRIME
              for x, (a, b) in enumerate(data, 2)]
    # Extend the values of the residual, of degree <=163, by forward differences.
    edges = []
    col = values[:164]
    while col:
        edges.append(col[-1])
        col = [(v-u) % PRIME for u, v in zip(col, col[1:])]
    assert edges[-1] != 0
    extended = values[:164]
    while len(extended) < 326:
        for j in reversed(range(163)):
            edges[j] = (edges[j] + edges[j+1]) % PRIME
        extended.append(edges[0])
    assert extended[:len(values)] == values
    return extended


def main():
    assert (KAPPA**2 + 2*KAPPA - 1) % PRIME == 0
    for name, digest in ((BASE, OLD_SHA), (CERT, COVER_SHA)):
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest
    assert determinant_degree(0) == 192
    source = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    row_sets = [row['rows'] for row in archive(CERT)['leading_records']]
    tables = []
    for n, s in ((7, 11), (17, 19)):
        data = resultant_samples(slice_polynomials(source['actual_original_physical_closed_Q'], row_sets, n, s))
        zero_jets(data, 0, 25)
        zero_jets(data, 1, 4)
        tables.append(residual_values(data))
    rows = []
    for x, vals in enumerate(zip(*tables), 2):
        powers = [pow(x, j, PRIME) for j in range(163)]
        rows.append([v * c % PRIME for v in vals for c in powers])
    det = int(nmod_mat(rows, PRIME).det())
    vandermonde = math.prod(math.factorial(j) % PRIME for j in range(326)) % PRIME
    assert det == 28358 and vandermonde == 38970
    assert -det * pow(vandermonde, -1, PRIME) % PRIME == 12064
    print('PASS genuine slice coefficients, exact Taylor orders 25 and 4, residual resultant 12064 modulo 65537')


if __name__ == '__main__':
    main()
