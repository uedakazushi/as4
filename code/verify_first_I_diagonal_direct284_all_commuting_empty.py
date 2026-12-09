"""Verify all nonexceptional commuting-parent exclusions using the second nil ratio."""
from collections import Counter
from hashlib import sha256
import gzip
import itertools
import json

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, fmpq_poly

from verify_first_I_diagonal_direct280_r_one_commuting_empty import (
    DIGEST, OLD, ORIGINAL, ROOT, normalize, primitive,
)

CERT = ROOT / "certificates/first_I_diagonal_direct284_all_commuting_empty.json.gz"
BASE = fmpq_mpoly_ctx.get(("n", "s", "r", "ell"))
RING = fmpq_mpoly_ctx.get(("n", "s", "r", "ell", "X", "Y", "j"))
n, s, r, ell, X, Y, j = RING.gens()
E = (s-r)*(n*r-r*r-r-1)+r*(s-1)*ell
UNITS = (s, r, s-1, s+1, n, n-1, n+1, n-3, r-1, E)
T = fmpq_poly([0, 1])


def physical(row):
    """Set k=0, A=r/u, C=(ell-r-1)/u with the original row-wide normalization."""
    n, s, r, ell = BASE.gens()
    low = min(j-a-b for h in row for _, j, a, b, _ in h.to_dict())
    result = []
    for p in row:
        h = BASE.constant(0)
        for (i, j, a, b, c), v in p.to_dict().items():
            exponent = j-a-b-low
            assert exponent >= 0 and not exponent % 2
            if not c:
                h += v*n**i*s**(exponent//2)*r**a*(ell-r-1)**b
        result.append(h)
    return normalize(result, (s,r,s-1,s+1,n,n-1,n+1,n-3))


def source_rows():
    assert sha256(ORIGINAL.read_bytes()).hexdigest() == DIGEST
    with gzip.open(ORIGINAL, "rt") as stream:
        original = json.load(stream)
    rows = original["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]["all15_literal_original_Q_in_physical_unit_phase"]
    assert [h["owner"] for h in rows] == list(range(15))
    matrix = [{tuple(t): fmpq_mpoly(v, OLD) for t,v in h["actual_x0_x1_x2_b_quadric"]} for h in rows]
    mons = sorted(set().union(*(set(h) for h in matrix)))
    assert len(mons) == 9 and all(sum(t) == 2 and t[2] <= 1 for t in mons)
    n, s, r, ell = BASE.gens()
    e = (s-r)*(n*r-r*r-r-1)+r*(s-1)*ell
    base_units = (s,r,s-1,s+1,n,n-1,n+1,n-3,e,r-1)
    # r(s-1)j b=2r(s^2-1)x0+2s(r+1)x1+(3sr-r+r^2+s)b.
    den = 2*r*(s*s-1)
    form = [((1,0,0,0),r*(s-1)), ((0,1,0,0),-2*s*(r+1)), ((0,0,0,1),r-r*r-s-3*s*r)]
    result = []
    for row in matrix:
        original = physical([row.get(t, OLD.constant(0)) for t in mons])
        new = {t: BASE.constant(0) for t in mons}
        for mo, coeff in zip(mons, original):
            for terms in itertools.product(form, repeat=mo[0]):
                p = coeff*den**(2-mo[0])
                dest = [0,*mo[1:]]
                for exponent, scale in terms:
                    p *= scale
                    dest = [i+j for i,j in zip(dest,exponent)]
                new[tuple(dest)] += p
        values = normalize([new[t] for t in mons], base_units)
        result.append(RING.from_dict({e+(t[1],t[2],t[0]): c for t,p in zip(mons,values) for e,c in p.to_dict().items()}))
    return result


def poly(values):
    return fmpq_poly([fmpq(v) for v in values])


def coefficient(f):
    return RING.from_dict({(0,0,0,0,0,0,i): c for i,c in enumerate(f.coeffs()) if c})


def replay(rows, instructions, closed=None):
    modulus = coefficient(closed) if closed is not None else None
    bounded = lambda f: f % modulus if modulus is not None else f
    sources = [bounded(f) for f in rows]
    history = []
    counts = Counter()
    boundary = fmpq_poly([1])
    for record in instructions:
        op, *args = record
        div = poly(args.pop()) if modulus is None else None
        if op == "input":
            i, = args
            assert 0 <= i < len(sources)
            value = sources[i]
        elif op in ("mul", "div"):
            i, h = args
            assert 0 <= i < len(history)
            if op == "mul":
                assert 0 <= h < 6
                value = history[i]*RING.gen(h)
            else:
                assert 0 <= h < len(UNITS)
                value, rem = divmod(history[i], UNITS[h])
                assert not rem
        else:
            assert op == "lin" and len(args) == 1 and args[0]
            value = RING.constant(0)
            for i, c in args[0]:
                assert 0 <= i < len(history)
                value += coefficient(poly(c))*history[i]
            value = bounded(value)
        if div is not None and div.degree() > 0:
            radical = div // div.gcd(div.derivative())
            boundary *= radical // boundary.gcd(radical)
            value, rem = divmod(value, coefficient(div))
            assert not rem
        value = primitive(value)
        assert len(value) <= 100000 and max(value.degrees()) <= 100
        history.append(value)
        counts[op] += 1
    last = history[-1]
    assert all(not any(t[:-1]) for t in last.to_dict())
    final = fmpq_poly([last[(0,0,0,0,0,0,i)] for i in range(last.degrees()[-1]+1)])
    if closed is None:
        assert final.degree() == 0 and final
    else:
        assert final.gcd(closed) == 1
    return counts, boundary


def check():
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    assert packet["variables"] == list(RING.names()) and packet["units"] == list(map(str, UNITS))
    sources = source_rows()
    counts = Counter()
    common = fmpq_poly()
    for instructions in packet["open"]:
        tally, boundary = replay(sources, instructions)
        common = common.gcd(boundary)
        counts.update(tally)
    fields = [poly(row["modulus"]) for row in packet["closed"]]
    cover = T*(T-1)*(T+1)
    for row, f in zip(packet["closed"], fields):
        assert f.degree() > 0
        cover *= f
        tally, _ = replay(sources, row["instructions"], f/f.leading_coefficient())
        counts.update(tally)
    assert common and not cover % common
    print("PASS all ordinary k=0 physical parents", len(fields), "closed ratio factors", dict(counts))


if __name__ == "__main__":
    check()
