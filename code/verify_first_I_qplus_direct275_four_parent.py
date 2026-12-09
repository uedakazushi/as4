"""Rebuild the six phase quadratics and their exact four-parent elimination."""
from hashlib import sha256
from math import comb
import gzip
import json
import resource
import signal
from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx
import verify_first_I_qplus_direct274_rank_two as rank
from verify_first_I_qplus_direct269_ray import ROOT, CERT, DIGEST, RING, ONE, ZERO, QUADRATICS, add, archive, at_origin, coefficient, fraction, multiply, negate, one, r, s, strip, v, Z, k
CERTIFICATE = ROOT / 'certificates/first_I_qplus_direct275_four_parent.json.gz'

def order_terms(terms, L, a):
    """Return the coefficient of m^a after the affine n, ell substitution."""
    deg = max([0] + [g[0] - a + g[3] for g, c in terms if g[3] <= a and g[0] >= a - g[3]])
    powers = [ONE]
    for e in range(a):
        powers.append(multiply(powers[-1], L))
    value = ZERO
    for (en, es, er, el, ek), c in terms:
        if el > a or en < a - el:
            continue
        h = en - a + el
        g = fmpq(c) * comb(en, a - el) * (r * r + r + 1) ** h * s ** es * r ** (er + deg - h) * k ** ek
        value = add(value, multiply((g, r ** deg), powers[el]))
    return value

def coeffs(row, degree, beta, mixed, L):
    """Expand the constant and Y-linear parts of one original row along the ray."""
    a = [[ZERO, ZERO] for i in range(degree + 1)]
    for (i, j, t), enc in row:
        den = at_origin(enc['den'])
        mult = (den[1] * beta ** t, den[0])
        for h in range(i):
            mult = multiply(mult, mixed)
        for h in range(degree + 1):
            a[h][j] = add(a[h][j], multiply(order_terms(enc['real'], L, h), mult))
    return a

def original_coefficients():
    assert sha256((ROOT / CERT).read_bytes()).hexdigest() == DIGEST
    packet = archive(CERT)['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    rows = packet['actual_h_one_all15_original_quadratics']
    S = s + 1
    beta = S * (1 + v)
    mixed = (Z - beta / 2, one)
    tau = Z - r * S
    L = fraction((r - 1) * S * r * (v - 1) - 2 * (s - r) * tau * v, 2 * tau * v * (s - 1))
    known = [s, s - 1, s + 1, r, r - 1, r + 1, v, v + 1, v - 1, tau, L[0], s - r, s - r * r]
    known.extend((r * (s * s - 1) - (s - r ** h) * Z for h in (1, 2)))
    reference = coeffs(rows[0], 1, beta, mixed, L)
    assert reference[0][1][0] == reference[0][1][1] and (not reference[1][1][0])
    Y = [negate(z[0]) for z in reference]
    ring = fmpq_mpoly_ctx.get(('y', 'z', 'T', 'k'))
    data = []
    for row_index in QUADRATICS:
        part = coeffs(rows[row_index], 2, beta, mixed, L)
        out = []
        for j, (value, y_coefficient) in enumerate(part):
            h = add(value, multiply(Y[0], y_coefficient))
            if j:
                h = add(h, multiply(Y[1], part[j - 1][1]))
            out.append(h)
        denominator = one
        for _, d in out:
            denominator *= d // denominator.gcd(d)
        assert strip(denominator, known).is_constant()
        columns = [n * (denominator // d) for n, d in out]
        common = columns[0]
        for z in columns[1:]:
            common = common.gcd(z)
        assert strip(common, known).is_constant()
        columns = [z // common for z in columns]
        assert not columns[0] % v ** 2 and (not columns[1] % v)
        columns[0] //= v ** 2
        columns[1] //= v
        assert [z.degrees()[3] for z in columns] == [0, 3, 5]
        row = []
        for z in columns:
            for j in range(int(z.degrees()[3]) + 1):
                h = coefficient(z, 3, j)
                row.append(ring.from_dict({e[:3] + e[4:]: c for e, c in h.to_dict().items()}))
        data.append(row)
    return data

def invariant_matrix(M):
    """Use one denominator per row, then descend to the two genuine parity rows."""
    C = M[0][0].context()
    x, a, T, k = C.gens()
    one = C.constant(1)
    U0 = [a, x, x - 1, x + 1, a - 1, a + 1, x - a, x - a * a, T]
    U1 = [x, x - 1, x + 1, a + x, a - x, a, a - 1, a * a - 2 * a + x * x, T, 1 - (a - 1) * T, 2 * a - T * (a * a - 2 * a + x * x)]
    V = [T, a - 1, x - 1, T + a, T + 2 * x - a, 2 * T * x + 2 * a * x - a * a, a - x, a, x]
    Y = []
    for row in M:
        row = rank.striprow([g.compose(x, a, a * (x + 1 + 2 * T), k) for g in row], U0)
        ds = max((g.degrees()[0] for g in row))
        row = [rank.clear(g, 0, 1 + x, 1 - x, ds) for g in row]
        dr = max((g.degrees()[1] for g in row))
        row = rank.striprow([rank.clear(g, 1, a + x, a - x, dr) for g in row], U1)
        for parity in (0, 1):
            R = rank.striprow([C.from_dict({g: c for g, c in h.to_dict().items() if g[0] % 2 == parity}) for h in row], U1)
            assert all((not g[0] % 2 for h in R for g in h.to_dict()))
            R = [C.from_dict({(g[0] // 2,) + g[1:]: c for g, c in h.to_dict().items()}) for h in R]
            d = max((2 * g[0] + g[1] - g[2] for h in R for g in h.to_dict()))
            A = []
            for h in R:
                val = C.constant(0)
                for (p, q, j, e), c in h.to_dict().items():
                    val += c * (T + a) ** (p + q) * (T + 2 * x - a) ** p * T ** (d - 2 * p - q + j) * k ** e
                A.append(val)
            Y.append(rank.striprow(A, V))
    sc = []
    for cols in [[0], range(1, 5), range(5, 11)]:
        g = one
        for unit in V:
            while all((not row[j] % unit for row in Y for j in cols)):
                g *= unit
                for row in Y:
                    for j in cols:
                        row[j] //= unit
        sc.append(g)
    assert sc[0] * sc[2] == sc[1] ** 2 * (x - 1) * (a - 1)
    F0 = (a - 1) * (x - 1) * (T + a) ** 2 * (T + 2 * x - a) ** 2
    F1 = (T + a) * (T + 2 * x - a) * (a - x)
    assert sc == [F0, F1, (a - x) ** 2]
    assert Y[3][0] == 256 * (1 - 2 * k) * x * a
    for i, j, sign in [(0, 4, -1), (1, 5, 1), (2, 8, 1), (3, 9, -1), (6, 10, 1), (7, 11, -1)]:
        assert all((a0 == sign * b0 for a0, b0 in zip(Y[i], Y[j])))
    return (Y, V)

def four_parent_equations(Y, V, indices):
    """Yield primitive determinantal and Veronese equations in the four invariant parents."""
    D = fmpq_mpoly_ctx.get(('y', 'z', 'T', 'v', 'k'))
    y, z, T, v, k = D.gens()
    f = k * k + 2 * k - 1

    def conv(g):
        return D.from_dict({p[:3] + (0,) + p[3:]: c for p, c in g.to_dict().items()})
    U = [conv(h) for h in V] + [v - 1, v + 1, v, v - 1 - 2 * z * v]
    Q = []
    for row in Y:
        R = list(map(conv, row))
        Q.append((R[0], sum((R[1 + j] * v ** j for j in range(4))), sum((R[5 + j] * v ** j for j in range(6)))))

    def det(i, j, h):
        A, B, E = [Q[q] for q in [i, j, h]]
        return rank.striprow([(A[0] * (B[1] * E[2] - B[2] * E[1]) - A[1] * (B[0] * E[2] - B[2] * E[0]) + A[2] * (B[0] * E[1] - B[1] * E[0])) % f], U)[0]

    def co(i, j):
        A, B = (Q[i], Q[j])
        K = [(A[1] * B[2] - A[2] * B[1]) % f, (A[2] * B[0] - A[0] * B[2]) % f, (A[0] * B[1] - A[1] * B[0]) % f]
        d = K[0]
        for h in K[1:]:
            d = d.gcd(h)
        assert rank.striprow([d], U)[0].is_constant()
        K = [h // d for h in K]
        return rank.striprow([(K[1] ** 2 * (z - 1) * (y - 1) - K[0] * K[2]) % f], U)[0]
    for index in indices:
        yield (det(*index) if len(index) == 3 else co(*index))

def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (1536 * 1024 ** 2, 1536 * 1024 ** 2))
    with gzip.open(CERTIFICATE, 'rt') as handle:
        certificate = json.load(handle)
    assert certificate['source_sha256'] == DIGEST
    assert certificate['variables'] == ['y', 'z', 'T', 'v', 'k']
    Y, units = invariant_matrix(original_coefficients())
    rows = [0, 1, 2, 3, 6, 7]
    assert certificate['matrix_rows'] == [[str(g) for g in Y[i]] for i in rows]
    ring = fmpq_mpoly_ctx.get(('y', 'z', 'T', 'v', 'k'))
    indices = certificate['minors']
    assert len(indices) == 35
    from itertools import combinations
    assert {tuple(g) for g in indices} == set(combinations(rows, 3)) | set(combinations(rows, 2))
    archive_equations = certificate['equations']
    assert len(archive_equations) == 35
    for j, (g, text) in enumerate(zip(four_parent_equations(Y, units, indices), archive_equations)):
        assert g == fmpq_mpoly(text, ring)
        assert g.degrees()[3] == (6 if j < 20 else 9)
        assert max((sum(m[:4]) for m in g.to_dict())) <= 25
    print('PASS exact four-parent chart, six native phase quadratics, twenty sextics, fifteen nonics.')
if __name__ == '__main__':
    verify()
