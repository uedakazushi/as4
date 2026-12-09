"""Check the opposite-parent conic and exclude both branches at uA=1."""
from collections import Counter
from hashlib import sha256
from itertools import product
from math import comb
import gzip
import json

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpz

from verify_first_I_diagonal_direct280_r_one_commuting_empty import (
    DIGEST, OLD, ORIGINAL, ROOT, normalize, primitive,
)

CERT = ROOT / "certificates/first_I_diagonal_direct285_r_one_all_ratios_empty.json.gz"
BASE = fmpq_mpoly_ctx.get(("n", "s", "ell", "k"))
LINEAR = ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))


def physical(row):
    n,s,ell,k = BASE.gens()
    low = min(j-a-b for x in row for _,j,a,b,_ in x.to_dict())
    out = []
    for x in row:
        val = BASE.constant(0)
        for (i,j,a,b,c), coeff in x.to_dict().items():
            exponent = j-a-b-low
            assert exponent >= 0 and not exponent % 2
            val += coeff*n**i*s**(exponent//2)*(ell-2)**b*k**c
        out.append(val)
    return normalize(out, (n,n-1,n+1,n-3,s,s-1,s+1,k-1,k+1,k*k+2*k-1))


def parent(row):
    m,s,h,k = BASE.gens()
    num_n = m-h+s*s+s+1
    num_ell = h-(s-1)**2
    degree = max(i+a for v in row for i,_,a,_ in v.to_dict())
    out = []
    for v in row:
        val = BASE.constant(0)
        for (i,j,a,b), coeff in v.to_dict().items():
            val += coeff*num_n**i*s**(degree-i-a+j)*num_ell**a*k**b
        out.append(val)
    return normalize(out, (m,s,s-1,s+1,k-1,k+1,k*k+2*k-1))


def opposite(row, mons):
    m,s,h,k = BASE.gens()
    one = BASE.constant(1)
    degree = max(sum(t) for t in mons)
    den = 2*(s*s-1)
    x0 = ((LINEAR[0],-one),(LINEAR[1],-s),(LINEAR[3],-s-1))
    x1 = ((LINEAR[1],one),(LINEAR[3],-one))
    out = {t: BASE.constant(0) for t in mons}
    for f,t in zip(row,mons):
        for p in product(x0, repeat=t[0]):
            for q in product(x1, repeat=t[1]):
                val = f*den**(degree-t[0])*2**(degree-t[1])
                dest = [0,0,t[2],t[3]]
                for exp,coeff in p+q:
                    dest = [a+b for a,b in zip(dest,exp)]
                    val *= coeff
                out[tuple(dest)] += val
    N = m-h+s*s+s+1
    units = (m,s,s-1,s+1,k-1,k+1,k*k+2*k-1,N,N-s,N+s,N-3*s)
    return normalize([out[t] for t in mons], units)


def sources():
    assert sha256(ORIGINAL.read_bytes()).hexdigest() == DIGEST
    with gzip.open(ORIGINAL, "rt") as stream:
        old = json.load(stream)
    pdata = old["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    gamma = physical([fmpq_mpoly(t, OLD) for t in pdata["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]])
    n,s,ell,_ = BASE.gens()
    assert any(gamma) and all(not t % (n+ell-3)**2 for t in gamma)
    data = old["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]["all15_literal_original_Q_in_physical_unit_phase"]
    assert [r["owner"] for r in data] == list(range(15))
    matrix = [{tuple(t): fmpq_mpoly(v, OLD) for t,v in r["actual_x0_x1_x2_b_quadric"]} for r in data]
    mons = sorted(set().union(*(set(r) for r in matrix)))
    assert len(mons) == 9 and all(sum(t) == 2 and t[2] <= 1 for t in mons)
    return mons, [opposite(parent(physical([r.get(t, OLD.constant(0)) for t in mons])), mons) for r in matrix]


def branch(rows, mons, name):
    """Use d=Z or d=sZ-(s-1)(k²-2k-1)/(k²-1) on the two closed parts."""
    raw = name == "conic"
    ring = fmpq_mpoly_ctx.get(("m","s","h","d","Z","Y","k") if raw else ("m","s","h","Z","Y","k"))
    m,s,h,*rest = ring.gens()
    if raw:
        d,Z,Y,k = rest
    else:
        Z,Y,k = rest
    N = m-h+s*s+s+1
    units = [s,s-1,s+1,m,N,N-s,N+s,N-3*s]
    if raw:
        units.extend((d,Z))
    else:
        units.append(Z)
        if name == "second":
            units.append(s*(k*k-1)*Z-(k*k-2*k-1)*(s-1))
    units.extend((k,k-1,k+1,k*k+2*k-1))
    one = ring.constant(1)
    den, slope, shift = (k*k-1,s*(k*k-1),-(k*k-2*k-1)*(s-1)) if name == "second" else (one,one,ring.constant(0))
    result = []
    for row in rows:
        f = ring.constant(0)
        for t,v in zip(mons,row):
            if raw:
                f += ring.from_dict({(a,b,c,*t[:3],e): q for (a,b,c,e),q in v.to_dict().items()})
            else:
                base = ring.from_dict({(a,b,c,0,0,e): q for (a,b,c,e),q in v.to_dict().items()})
                for i in range(t[0]+1):
                    f += base*den**(2-t[0])*slope**i*shift**(t[0]-i)*comb(t[0],i)*Z**(t[1]+i)*Y**t[2]
        if not raw:
            # The phase units are polynomials in this ring. Keep the quotient
            # after division rather than using coefficient-wise normalization.
            for u in units:
                while not f % u:
                    f //= u
            f /= f.leading_coefficient()
        result.append(f)
    return ring, units, result


def replay(data, ring, units, src):
    assert data["variables"] == list(ring.names()) and data["units"] == list(map(str, units))
    history = []
    counts = Counter()
    for op, *args in data["instructions"]:
        if op == "source":
            i, = args
            assert 0 <= i < len(src)
            value = src[i]
        elif op in ("multiply","divide"):
            i,h = args
            assert 0 <= i < len(history)
            if op == "multiply":
                assert 0 <= h < len(ring.gens())
                value = history[i]*ring.gen(h)
            else:
                assert 0 <= h < len(units)
                value, rem = divmod(history[i], units[h])
                assert not rem
        else:
            assert op == "combine" and args
            value = ring.constant(0)
            for i,a in args:
                assert 0 <= i < len(history)
                value += fmpz(a)*history[i]
        value = primitive(value)
        assert len(value) <= 100000 and max(value.degrees()) <= 100
        history.append(value)
        counts[op] += 1
    return history[-1], counts


def check():
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    mons, rows = sources()
    counts = Counter()
    for name in ("conic","first","second"):
        ring, units, src = branch(rows, mons, name)
        end, tally = replay(packet[name], ring, units, src)
        counts.update(tally)
        if name == "conic":
            _,s,_,d,Z,_,k = ring.gens()
            conic = (d-Z)*((k*k-1)*(s*Z-d)-(k*k-2*k-1)*(s-1))
            assert end in (conic, -conic)
        else:
            assert end.is_constant() and end
    print("PASS uA=1 unrestricted physical parents", dict(counts))


if __name__ == "__main__":
    check()
