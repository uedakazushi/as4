"""Verify a monic phase cubic above the whole unrestricted physical beta chart."""
import gzip
import json
from hashlib import sha256
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "certificates/first_I_diagonal_global_nonexceptional_parent_physical_beta_AS_unit_all15_original_Q_main_P_beta_square_linear_affine_three_phase_qplus_closed_units.json.gz"
DIGEST = "edad38f6403bb1ab1641cf8cd0cf8ac4263ae47a0303285b4c87bf3210419c9b"
WEIGHTS = ROOT / "certificates/first_I_unrestricted_beta_phase_cubic.json.gz"
NATIVE = fmpq_mpoly_ctx.get(("n", "u", "A", "C", "k"))
RING = fmpq_mpoly_ctx.get(("n", "s", "r", "h", "k"))
n, s, r, h, k = RING.gens()
ZERO = RING.constant(0)
FIXED_UNITS = (s, s - 1, s + 1, r, k - 1, k + 1, k * k + 2 * k - 1)
PARENT_UNITS = (n, n - 1, n + 1, n - 3) + FIXED_UNITS


def primitive(row, units):
    if not any(row):
        return row
    for u in units:
        while all(not q % u for q in row):
            row = [q // u for q in row]
    first = next(q for q in row if q)
    return [q / first.leading_coefficient() for q in row]


def clear(poly, index, numerator):
    """Substitute numerator/r, multiplying by the minimum clearing power of r."""
    if not poly:
        return ZERO
    degree = poly.degrees()[index]
    groups = [{} for _ in range(degree + 1)]
    for e, c in poly.to_dict().items():
        groups[e[index]][e[:index] + (0,) + e[index + 1:]] = c
    return sum((RING.from_dict(group) * numerator ** j * r ** (degree - j)
                for j, group in enumerate(groups) if group), ZERO)


def compact_minors():
    assert sha256(SOURCE.read_bytes()).hexdigest() == DIGEST
    with gzip.open(SOURCE, "rt") as stream:
        packet = json.load(stream)["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
    phase = packet["all15_literal_original_Q_in_physical_unit_phase"]
    matrix = []
    for row in phase:
        native = {tuple(e): q for e, q in row["actual_x0_x1_x2_b_quadric"]}
        pair = [fmpq_mpoly(native[e], NATIVE).to_dict() for e in ((1, 0, 1, 0), (2, 0, 0, 0))]
        floor = min(j - a - c for part in pair for _, j, a, c, _ in part)
        assert all((j - a - c - floor) % 2 == 0 for part in pair for _, j, a, c, _ in part)
        mapped = [RING.from_dict({(i, (j-a-c-floor)//2, a, c, l): value
                                  for (i, j, a, c, l), value in part.items()}) for part in pair]
        matrix.append(primitive(mapped, PARENT_UNITS))
    anchor, square = matrix[10]
    assert primitive([anchor], PARENT_UNITS)[0].is_constant()
    minors = [primitive([anchor * a - square * b], PARENT_UNITS)[0] for b, a in matrix]
    assert minors[3] == n*s*r - 2*s*s + s + r*h
    reduced = [primitive([clear(q, 3, 2*s*s - s - n*s*r)], PARENT_UNITS)[0] for q in minors]
    # The polynomial variable n now represents m=nr-2s. No old n-unit is used afterwards.
    compact = [primitive([clear(q, 0, n + 2*s)], FIXED_UNITS)[0] for q in reduced if q]
    assert len(compact) == 12
    return compact


def main():
    polys = compact_minors()
    with gzip.open(WEIGHTS, "rt") as stream:
        packet = json.load(stream)
    assert packet["source_sha256"] == DIGEST and len(packet["weights"]) == len(polys)
    ws = [fmpq_mpoly(q, RING) for q in packet["weights"]]
    assert sum((a*b for a, b in zip(ws, polys)), ZERO) == (s*(s-1)*(s+1)*(k-1))**3
    print("PASS unrestricted beta chart, monic phase cubic and uniform length at most three over x1.")


if __name__ == "__main__":
    main()
