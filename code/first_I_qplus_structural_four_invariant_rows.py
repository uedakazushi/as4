"""Recover the joint phase equations, including the cubics, from the original 15 rows."""
from hashlib import sha256

from flint import fmpq_mpoly_ctx

import verify_first_I_qplus_direct275_four_parent as quadratic

RING = fmpq_mpoly_ctx.get(("y", "z", "T", "v", "g", "k"))
BASE = fmpq_mpoly_ctx.get(("y", "z", "T", "k"))
CUBIC_INDICES = (6, 7, 8, 9, 11, 12, 13)


def original_cubics():
    """Substitute the two affine phase relations and use lambda=v/m."""
    q = quadratic
    assert sha256((q.ROOT / q.CERT).read_bytes()).hexdigest() == q.DIGEST
    packet = q.archive(q.CERT)["fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference"]
    rows = packet["actual_h_one_all15_original_quadratics"]
    s, r, Z, v, _ = q.RING.gens()
    S = s + 1
    beta = S * (1 + v)
    mixed = (Z - beta / 2, q.one)
    tau = Z - r * S
    L = q.fraction((r - 1) * S * r * (v - 1) - 2 * (s - r) * tau * v, 2 * tau * v * (s - 1))
    units = [s, s - 1, S, r, r - 1, r + 1, v, v + 1, v - 1, tau, L[0], s - r, s - r * r]
    units.extend(r * (s * s - 1) - (s - r ** power) * Z for power in (1, 2))
    ref = q.coeffs(rows[0], 1, beta, mixed, L)
    assert ref[0][1][0] == ref[0][1][1] and not ref[1][1][0]
    Y0, Y1 = [q.negate(h[0]) for h in ref]
    for i in CUBIC_INDICES:
        source = rows[i]
        for (_, y_degree, _), enc in source:
            assert not enc["imag"] and y_degree in (0, 1)
            assert all(not e[0] and not e[3] for e, _ in enc["den"])
            assert all(e[0] + e[3] + y_degree <= 3 for e, _ in enc["real"])
        coeffs = q.coeffs(source, 3, beta, mixed, L)
        unscaled = []
        for j, (value, y_coefficient) in enumerate(coeffs):
            h = q.add(value, q.multiply(Y0, y_coefficient))
            if j:
                h = q.add(h, q.multiply(Y1, coeffs[j - 1][1]))
            unscaled.append(h)
        denominator = q.one
        for _, d in unscaled:
            denominator *= d // denominator.gcd(d)
        assert q.strip(denominator, units).is_constant()
        blocks = [a * (denominator // d) * v ** j for j, (a, d) in enumerate(unscaled)]
        common = blocks[0]
        for h in blocks[1:]:
            common = common.gcd(h)
        assert q.strip(common, units).is_constant()
        blocks = [h // common for h in blocks]
        assert [h.degrees()[3] for h in blocks] == [0, 3, 5, 6]
        row = []
        for block in blocks:
            for j in range(int(block.degrees()[3]) + 1):
                coeff = q.coefficient(block, 3, j)
                row.append(BASE.from_dict({e[:3] + e[4:]: c for e, c in coeff.to_dict().items()}))
        yield row


def descend(row, units):
    """Apply the same unit and denominator to every coefficient in a row."""
    x, a, T, k = BASE.gens()
    first = [a, x, x - 1, x + 1, a - 1, a + 1, x - a, x - a * a, T]
    second = [x, x - 1, x + 1, a + x, a - x, a, a - 1, a * a - 2 * a + x * x,
              T, 1 - (a - 1) * T, 2 * a - T * (a * a - 2 * a + x * x)]
    normalize = quadratic.rank.striprow
    clear = quadratic.rank.clear
    row = normalize([h.compose(x, a, a * (x + 1 + 2 * T), k) for h in row], first)
    ds = max(h.degrees()[0] for h in row)
    row = [clear(h, 0, 1 + x, 1 - x, ds) for h in row]
    dr = max(h.degrees()[1] for h in row)
    row = normalize([clear(h, 1, a + x, a - x, dr) for h in row], second)
    for parity in (0, 1):
        part = [BASE.from_dict({e: c for e, c in h.to_dict().items() if e[0] % 2 == parity}) for h in row]
        part = normalize(part, second)
        assert all(e[0] % 2 == 0 for h in part for e in h.to_dict())
        part = [BASE.from_dict({(e[0] // 2,) + e[1:]: c for e, c in h.to_dict().items()}) for h in part]
        degree = max(2 * i + j - l for h in part for i, j, l, _ in h.to_dict())
        transformed = []
        for h in part:
            poly = BASE.constant(0)
            for (i, j, l, n), c in h.to_dict().items():
                poly += c * (T + a) ** (i + j) * (T + 2 * x - a) ** i * T ** (degree - 2 * i - j + l) * k ** n
            transformed.append(poly)
        yield normalize(transformed, units)


def phase_row(blocks):
    _, _, _, v, g, k = RING.gens()
    result = RING.constant(0)
    for power, block in enumerate(reversed(blocks)):
        for j, h in enumerate(block):
            a = RING.from_dict({e[:3] + (0, 0) + e[3:]: c for e, c in h.to_dict().items()})
            result += g ** power * v ** j * a
    return result % (k * k + 2 * k - 1)


def source_rows():
    """Generate six quadratics and fourteen cubic parity necessities in g."""
    y, z, T, _ = BASE.gens()
    quadratic_rows, units = quadratic.invariant_matrix(quadratic.original_coefficients())
    rows = []
    for i in (0, 1, 2, 3, 6, 7):
        h = quadratic_rows[i]
        rows.append(phase_row([h[:1], h[1:5], [(y - 1) * (z - 1) * q for q in h[5:]]]))
    # g=(F0/F1)*lambda, using the two proven common column factors.
    F0 = (z - 1) * (y - 1) * (T + z) ** 2 * (T + 2 * y - z) ** 2
    F1 = (T + z) * (T + 2 * y - z) * (z - y)
    common = F0.gcd(F1)
    numerator, denominator = F1 // common, F0 // common
    scales = [numerator ** (3 - j) * denominator ** j for j in range(4)]
    widths = (1, 4, 6, 7)
    for row in original_cubics():
        for coeffs in descend(row, units):
            scaled = [scale for scale, width in zip(scales, widths) for _ in range(width)]
            h = quadratic.rank.striprow([a * b for a, b in zip(coeffs, scaled)], units)
            rows.append(phase_row([h[:1], h[1:5], h[5:11], h[11:]]))
    return rows
