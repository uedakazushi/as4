"""The scalar determining the reciprocal-parent trace is everywhere invertible."""
import gzip
import json
from functools import cache

from flint import fmpq, fmpq_mpoly_ctx

from first_I_direct290_phase_parity_rows import normalize
from first_I_unrestricted_symmetric_swap_rows import symmetric_rows, unit_list
from verify_first_I_diagonal_direct280_r_one_commuting_empty import ROOT
from verify_first_I_diagonal_direct285_r_one_all_ratios_empty import replay

BASE = fmpq_mpoly_ctx.get(("b","g","m"))
b,g,m = BASE.gens()
CERT = ROOT / "certificates/first_I_unrestricted_reciprocal_trace_graph.json.gz"


def multiply(pair, other):
    a,b = pair
    c,d = other
    return (a*c-b*d/2, a*d+b*c)


@cache
def coefficient(d_power, k_power):
    # zeta^2=-1/2, k=1+zeta, D=-(1+4*zeta)/3
    q = (fmpq(1),fmpq(0))
    for _ in range(d_power):
        q = multiply(q,(-fmpq(1,3),-fmpq(4,3)))
    for _ in range(k_power):
        q = multiply(q,(fmpq(1),fmpq(1)))
    return q


def components(poly):
    terms = [{},{}]
    for (c,x,h,lam,trace,k),v in poly.to_dict().items():
        assert h == 0
        monomial = (c,x+c,trace)
        for i,a in enumerate(coefficient(lam,k)):
            term = terms[i]
            term[monomial] = term.get(monomial,0)+a*v
    return [BASE.from_dict(vals).compose(b+1,g,m+2*b) for vals in terms]


def special_source():
    units = []
    for gate in unit_list(diagonal=True):
        a,z = components(gate)
        norm = a*a+z*z/2
        assert norm
        for f,_ in norm.factor()[1]:
            if f not in units:
                units.append(f)
    rows = []
    for poly in symmetric_rows(diagonal=True):
        for q in components(poly):
            q = normalize(q,units)
            if q and q not in rows:
                rows.append(q)
    return rows,units


def check():
    ring = fmpq_mpoly_ctx.get(("k","d"))
    k,d = ring.gens()
    for j,b,extra in [(2-k,ring.constant(1),2*k*k-4*k+3),(k+1,k-1,ring.constant(1))]:
        A = j*b*(k*k-1)*d**3 + k*(j*j-b*b)
        B = k*(j*j-2*j*b-b*b)*d+j*b*(k*k-2*k-1)*d*d
        gates = [k,k-1,k+1,j,j-b,j+b,k*k-2*k-1,k*k+2*k-1]
        scalar = normalize(A.resultant(B,1),[gate for gate in gates if not gate.is_constant()])
        assert scalar == extra/extra.leading_coefficient()
    rows,units = special_source()
    with gzip.open(CERT,"rt") as stream:
        packet = json.load(stream)
    out,counts = replay(packet,BASE,units,rows)
    assert out in (BASE.constant(1),BASE.constant(-1))
    assert sum(counts.values()) == 182
    print("PASS. The reciprocal-parent trace is regular at every point of both intrinsic-ratio branches.")


if __name__ == "__main__":
    check()
