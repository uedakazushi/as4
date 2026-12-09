"""Verify the unit ideal on E=0 for all nonexceptional physical ratios."""
from collections import Counter
from hashlib import sha256
import gzip
import json
from math import gcd, lcm

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, fmpq_poly

from verify_first_I_diagonal_direct280_r_one_commuting_empty import DIGEST, OLD, ORIGINAL, ROOT, normalize
from verify_first_I_diagonal_direct281_e_zero_commuting_empty import check as commuting_case

CERT = ROOT / "certificates/first_I_diagonal_direct282_e_zero_all_ratios_empty.json.gz"
BASE = fmpq_mpoly_ctx.get(("n", "s", "r", "k"))
RING = fmpq_mpoly_ctx.get(("n", "s", "r", "x", "y", "z", "k"))
n, s, r, x, y, z, k = RING.gens()
M = n*r-r*r-r-1
B = n*s*r-s*s-s*r-r*r
F = k*k+2*k-1
GAMMA = F*(r*(s*s-1)*x+s*(r+1)*y+s*r+(s+r*r)/2)+r*(1-s)
UNITS = (s, r, s-1, s+1, n, n-1, n+1, n-3, r-1, s-r, M, B, GAMMA)
T = fmpq_poly([0, 1])


def physical(row, units):
    """Clear one common denominator after substituting both actual parent coordinates."""
    n, s, r, k = BASE.gens()
    den = r*(s-1)
    num = -(s-r)*(n*r-r*r-r-1)-den*(r+1)
    power = max(h.degrees()[3] for h in row)
    low = min(j-a-b for h in row for _, j, a, b, _ in h.to_dict())
    values = []
    for h in row:
        f = BASE.constant(0)
        for (i, j, a, b, e), coeff in h.to_dict().items():
            exponent = j-a-b-low
            assert exponent >= 0 and not exponent % 2
            f += coeff*n**i*s**(exponent//2)*r**a*num**b*k**e*den**(power-b)
        values.append(f)
    return normalize(values, units)


def to_phase(forms, mons):
    return RING.from_dict({(i,j,a,*mo[:3],e): c for mo, h in zip(mons, forms) for (i,j,a,e), c in h.to_dict().items()})


def sources():
    assert sha256(ORIGINAL.read_bytes()).hexdigest() == DIGEST
    with gzip.open(ORIGINAL, "rt") as stream:
        original = json.load(stream)
    n, s, r, k = BASE.gens()
    standard = (s, s-1, s+1, r, n, n-1, n+1, n-3, k-1, k+1, k*k+2*k-1)
    m = n*r-r*r-r-1
    b = n*s*r-s*s-s*r-r*r
    extra = (r-1, s-r, m, b)
    pdata = original["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    gamma = physical([fmpq_mpoly(u, OLD) for u in pdata["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]], standard)
    assert all(not c % ((r-1)**2*(s-r)*m**2*b) for c in gamma)
    gamma = normalize(gamma, standard+extra)
    assert to_phase(gamma, ((1,0,0),(0,1,0),(0,0,1),(0,0,0))) == GAMMA
    rows = original["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]["all15_literal_original_Q_in_physical_unit_phase"]
    assert [h["owner"] for h in rows] == list(range(15))
    matrix = [{tuple(t): fmpq_mpoly(v, OLD) for t,v in h["actual_x0_x1_x2_b_quadric"]} for h in rows]
    mons = sorted(set().union(*(set(h) for h in matrix)))
    assert len(mons) == 9 and all(sum(t) == 2 and t[2] <= 1 for t in mons)
    return [to_phase(physical([row.get(t, OLD.constant(0)) for t in mons], standard+extra), mons) for row in matrix]


def coefficient(a):
    return RING.from_dict({(0,0,0,0,0,0,i): v for i, v in enumerate(a.coeffs()) if v})


def poly(values):
    return fmpq_poly([fmpq(c) for c in values])


def replay(src, instructions, boundary, minpoly=None):
    """All operations use Q[k]. In a closed case also check each equality modulo minpoly."""
    modulus = coefficient(minpoly) if minpoly is not None else None
    bounded = lambda p: p % modulus if modulus is not None else p
    base = [bounded(h) for h in src]
    units = [bounded(h) for h in UNITS]
    if modulus is not None:
        # Gamma is primitive in its phase variables. Normalize its highest base
        # monomial by a certified inverse in the constant coefficient algebra.
        lc = (T*T+2*T-1) % minpoly
        d, inv_lc, _ = lc.xgcd(minpoly)
        assert d == 1
        inv = coefficient(inv_lc)
        monic_gamma = bounded(inv*units[-1])
    history = []
    counts = Counter()
    for node in instructions:
        op, *args = node
        d = poly(args.pop()) if modulus is None else None
        if op == "input":
            i, = args
            assert 0 <= i < len(base)
            value = base[i]
        elif op in ("mul", "div"):
            i, j = args
            assert 0 <= i < len(history)
            if op == "mul":
                assert 0 <= j < 6
                value = history[i]*RING.gen(j)
            else:
                assert 0 <= j < len(units)
                if modulus is not None and j == len(units)-1:
                    q, rem = divmod(history[i], monic_gamma)
                    assert not bounded(rem)
                    value = bounded(q*inv)
                else:
                    value, rem = divmod(history[i], units[j])
                    assert not rem
                assert not bounded(history[i]-value*units[j])
        else:
            assert op == "lin" and len(args) == 1 and args[0]
            value = RING.constant(0)
            for i, coeffs in args[0]:
                assert 0 <= i < len(history)
                value += coefficient(poly(coeffs))*history[i]
            value = bounded(value)
        if d is not None and d.degree() > 0:
            assert boundary is not None
            a = d
            while a.degree() > 0:
                common = a.gcd(boundary)
                assert common.degree() > 0
                a //= common
            value, rem = divmod(value, coefficient(d))
            assert not rem
        cs = value.coeffs()
        assert cs
        value *= fmpq(lcm(*(int(a.q) for a in cs)), gcd(*(int(a.p) for a in cs)))
        assert len(value) <= 100000 and max(value.degrees()) <= 100
        history.append(value)
        counts[op] += 1
    last = history[-1]
    assert all(not any(t[:-1]) for t in last.to_dict())
    final = fmpq_poly([last[(0,0,0,0,0,0,i)] for i in range(last.degrees()[-1]+1)])
    if modulus is None:
        assert final.degree() == 0 and final
    else:
        assert final.gcd(minpoly) == 1
    return counts


def check():
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    assert packet["variables"] == list(RING.names()) and packet["units"] == list(map(str, UNITS))
    src = sources()
    fields = [poly(row["modulus"]) for row in packet["closed"]]
    boundary = T*(T-1)*(T+1)*(T*T+2*T-1)
    for f in fields:
        assert f.degree() > 0
        boundary *= f
    counts = replay(src, packet["open"], boundary)
    for row, f in zip(packet["closed"], fields):
        counts.update(replay(src, row["instructions"], None, f/f.leading_coefficient()))
    commuting_case()
    print("PASS all nonexceptional intrinsic ratios on physical E=0", len(fields), "extra closed factors", dict(counts))


if __name__ == "__main__":
    check()
