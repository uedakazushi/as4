"""Exclude commuting intrinsic parents on the full physical E=0 divisor over Q."""
from collections import Counter
from hashlib import sha256
import gzip
import json

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpz

from verify_first_I_diagonal_direct280_r_one_commuting_empty import (
    DIGEST, OLD, ORIGINAL, ROOT, normalize, primitive,
)

CERT = ROOT / "certificates/first_I_diagonal_direct281_e_zero_commuting_empty.json.gz"
BASE = fmpq_mpoly_ctx.get(("n", "s", "r", "ell"))
n0, s0, r0, ell0 = BASE.gens()
M0 = n0*r0 - r0*r0 - r0 - 1
B0 = n0*s0*r0 - s0*s0 - s0*r0 - r0*r0
STANDARD = (s0, r0, s0-1, s0+1, n0, n0-1, n0+1, n0-3)
EXTRA = (r0-1, s0-r0, M0, B0)
RING = fmpq_mpoly_ctx.get(("n", "s", "r", "x", "y", "z"))
n, s, r, x, y, z = RING.gens()
M = n*r - r*r - r - 1
B = n*s*r - s*s - s*r - r*r
UNITS = (s, r, s-1, s+1, n, n-1, n+1, n-3, r-1, s-r, M, B)


def specialize(row):
    """Clear homogeneously under A=r/u, C=(ell-r-1)/u at k=0."""
    low = min(j-a-b for f in row for _, j, a, b, _ in f.to_dict())
    out = []
    for f in row:
        val = BASE.constant(0)
        for (i, j, a, b, c), coeff in f.to_dict().items():
            exponent = j-a-b-low
            assert exponent >= 0 and not exponent % 2
            if not c:
                val += coeff*n0**i*s0**(exponent//2)*r0**a*(ell0-r0-1)**b
        out.append(val)
    out = normalize(out, STANDARD)
    denominator = r0*(s0-1)
    numerator = ell0-(s0-r0)*M0
    degree = max(f.degrees()[3] for f in out)
    replaced = []
    for f in out:
        h = BASE.constant(0)
        for (i, j, a, b), coeff in f.to_dict().items():
            h += coeff*n0**i*s0**j*r0**a*numerator**b*denominator**(degree-b)
        replaced.append(h)
    # The fourth slot of numerator is now E. Conventional normalization before
    # specialization is needed to match the frozen native coefficient choices.
    return [h.subs({"ell": 0}) for h in normalize(replaced, STANDARD)]


def source_rows():
    assert sha256(ORIGINAL.read_bytes()).hexdigest() == DIGEST
    with gzip.open(ORIGINAL, "rt") as stream:
        original = json.load(stream)
    p = original["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    gamma = specialize([fmpq_mpoly(t, OLD) for t in p["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]])
    assert any(gamma)
    divisor = (r0-1)**2*(s0-r0)*M0**2*B0
    assert all(not q % divisor for q in gamma)
    # Each factor of divisor is a unit at every AS point since gamma is a unit.
    gamma = normalize(gamma, STANDARD + EXTRA)
    assert gamma == [r0*(s0*s0-1), s0*(r0+1), 0, (4*s0*r0+s0+r0*r0-2*r0)/2]
    qdata = original["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
    rows = qdata["all15_literal_original_Q_in_physical_unit_phase"]
    assert [r["owner"] for r in rows] == list(range(15))
    matrices = [{tuple(m): fmpq_mpoly(t, OLD) for m, t in r["actual_x0_x1_x2_b_quadric"]} for r in rows]
    mons = sorted(set().union(*(set(h) for h in matrices)))
    assert len(mons) == 9 and all(sum(t) == 2 and t[2] <= 1 for t in mons)
    result = []
    for h in matrices:
        values = normalize(specialize([h.get(t, OLD.constant(0)) for t in mons]), STANDARD + EXTRA)
        result.append(RING.from_dict({e[:3] + t[:3]: c for t, f in zip(mons, values) for e, c in f.to_dict().items()}))
    return result


def check():
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    assert packet["variables"] == list(RING.names()) and packet["units"] == list(map(str, UNITS))
    sources = source_rows()
    history = []
    counts = Counter()
    for op, *args in packet["instructions"]:
        if op == "source":
            i, = args
            assert 0 <= i < len(sources)
            f = sources[i]
        elif op in ("multiply", "divide"):
            i, j = args
            assert 0 <= i < len(history)
            if op == "multiply":
                assert 0 <= j < len(RING.gens())
                f = history[i]*RING.gen(j)
            else:
                assert 0 <= j < len(UNITS)
                f, rem = divmod(history[i], UNITS[j])
                assert not rem
        else:
            assert op == "combine" and args
            f = RING.constant(0)
            for i, a in args:
                assert 0 <= i < len(history)
                f += fmpz(a)*history[i]
        f = primitive(f)
        assert max(f.degrees()) <= 100 and len(f) < 100000
        history.append(f)
        counts[op] += 1
    assert history[-1] == -1
    print("PASS E=0, k=0 all commuting-parent AS exclusions", dict(counts))


if __name__ == "__main__":
    check()
