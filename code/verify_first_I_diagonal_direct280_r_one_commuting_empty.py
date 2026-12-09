"""Check the rational unit certificate for the physical r=1 commuting parent."""
from collections import Counter
from hashlib import sha256
import gzip
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, fmpz

ROOT = Path(__file__).resolve().parents[1]
ORIGINAL = ROOT / "certificates/first_I_diagonal_global_nonexceptional_parent_physical_beta_AS_unit_all15_original_Q_main_P_beta_square_linear_affine_three_phase_qplus_closed_units.json.gz"
DIGEST = "edad38f6403bb1ab1641cf8cd0cf8ac4263ae47a0303285b4c87bf3210419c9b"
CERT = ROOT / "certificates/first_I_diagonal_direct280_r_one_commuting_empty.json.gz"
OLD = fmpq_mpoly_ctx.get(("n", "u", "A", "C", "k"))
BASE = fmpq_mpoly_ctx.get(("n", "s", "ell"))
RING = fmpq_mpoly_ctx.get(("m", "s", "h", "x", "y", "g"))
m, s, h, x, y, g = RING.gens()
N = m - h + s*s + s + 1
UNITS = (s, s - 1, s + 1, m, N, N - s, N + s, N - 3*s, g)


def normalize(row, units):
    """Remove only factors that are units on the current chart."""
    row = list(row)
    assert any(row)
    for a in units:
        while all(not v % a for v in row):
            row = [v // a for v in row]
    lead = next(v.leading_coefficient() for v in row if v)
    return [v / lead for v in row]


def physical(row):
    """Set A=1/u, C=(ell-2)/u, k=0, and clear a single power of u."""
    n, s, ell = BASE.gens()
    low = min(e[1] - e[2] - e[3] for f in row for e in f.to_dict())
    out = []
    for f in row:
        total = BASE.constant(0)
        for (a, b, c, d, j), coeff in f.to_dict().items():
            exponent = b - c - d - low
            assert exponent >= 0 and not exponent % 2
            if not j:
                total += coeff * n**a * s**(exponent // 2) * (ell - 2)**d
        out.append(total)
    return normalize(out, (n, n-1, n+1, n-3, s, s-1, s+1))


def parent(row):
    """m=s(n+ell-3), h=(s-1)^2+s*ell. The first/third BASE slots now mean m/h."""
    m, s, h = BASE.gens()
    num_n = m - h + s*s + s + 1
    num_ell = h - (s-1)**2
    power = max(a + c for f in row for a, _, c in f.to_dict())
    out = []
    for p in row:
        f = BASE.constant(0)
        for (a, b, c), coeff in p.to_dict().items():
            f += coeff * num_n**a * s**(power-a-c+b) * num_ell**c
        out.append(f)
    return normalize(out, (m, s, s-1, s+1))


def source_rows():
    assert sha256(ORIGINAL.read_bytes()).hexdigest() == DIGEST
    with gzip.open(ORIGINAL, "rt") as stream:
        original = json.load(stream)
    qdata = original["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
    rows = qdata["all15_literal_original_Q_in_physical_unit_phase"]
    assert [r["owner"] for r in rows] == list(range(15))
    matrices = [{tuple(m): fmpq_mpoly(h, OLD) for m, h in r["actual_x0_x1_x2_b_quadric"]} for r in rows]
    mons = sorted(set().union(*(set(r) for r in matrices)))
    assert len(mons) == 9 and all(sum(a) == 2 and a[2] <= 1 for a in mons)
    pdata = original["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    raw = [fmpq_mpoly(h, OLD) for h in pdata["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]]
    gamma = physical(raw)
    n0, s0, ell0 = BASE.gens()
    assert all(not f % (n0 + ell0 - 3)**2 for f in gamma)
    # At an AS point gamma is a unit, so m can now be inverted.
    gamma = parent(gamma)
    m0, s0, h0 = BASE.gens()
    N0 = m0 - h0 + s0*s0 + s0 + 1
    base_units = (s0, s0-1, s0+1, m0, N0, N0-s0, N0+s0, N0-3*s0)
    gamma = normalize(gamma, base_units)
    assert normalize([gamma[2]], base_units) == [BASE.constant(1)]
    # g denotes the linear form gamma after all preceding common unit scalings.
    result = []
    for r in matrices:
        row = parent(physical([r.get(t, OLD.constant(0)) for t in mons]))
        new = [v * gamma[2] if not t[2] else v for t, v in zip(mons, row)]
        for t, value in zip(mons, row):
            if t[2]:
                for j in (0, 1, 3):
                    dest = list(t)
                    dest[2] -= 1
                    dest[j] += 1
                    new[mons.index(tuple(dest))] -= value * gamma[j]
        new = normalize(new, base_units)
        result.append(RING.from_dict({e + t[:3]: c for t, f in zip(mons, new) for e, c in f.to_dict().items()}))
    return result


def primitive(p):
    co = p.coeffs()
    assert co
    return p * fmpq(lcm(*(int(a.q) for a in co)), gcd(*(int(a.p) for a in co)))


def replay(rows, instructions):
    history = []
    counts = Counter()
    for op, *args in instructions:
        if op == "source":
            i, = args
            assert 0 <= i < len(rows)
            p = rows[i]
        elif op in ("divide", "multiply"):
            i, j = args
            assert 0 <= i < len(history)
            if op == "divide":
                assert 0 <= j < len(UNITS)
                p, rem = divmod(history[i], UNITS[j])
                assert not rem
            else:
                assert 0 <= j < len(RING.gens())
                p = history[i] * RING.gen(j)
        else:
            assert op == "combine" and args
            p = RING.constant(0)
            for i, a in args:
                assert 0 <= i < len(history)
                p += fmpz(a) * history[i]
        p = primitive(p)
        assert max(p.degrees()) <= 100 and len(p) < 100000
        history.append(p)
        counts[op] += 1
    assert history[-1] == 1
    return counts


if __name__ == "__main__":
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    assert packet["variables"] == list(RING.names())
    assert packet["units"] == list(map(str, UNITS))
    counts = replay(source_rows(), packet["instructions"])
    print("PASS r=1, k=0 all commuting-parent AS exclusions", dict(counts))
