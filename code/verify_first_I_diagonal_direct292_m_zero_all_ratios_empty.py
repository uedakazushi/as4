"""Exclude n=1+r+1/r in the unrestricted physical two-parent chart."""
import gzip
import json
from functools import cache

from flint import fmpq_mpoly_ctx

from first_I_direct290_phase_parity_rows import normalize, parity_rows
from verify_first_I_diagonal_direct280_r_one_commuting_empty import ROOT
from verify_first_I_diagonal_direct285_r_one_all_ratios_empty import replay

RING = fmpq_mpoly_ctx.get(("nu", "y", "v", "H", "k"))
CERT = ROOT / "certificates/first_I_diagonal_direct292_m_zero_all_ratios_empty.json.gz"


def chart_units():
    nu,y,v,H,k = RING.gens()
    return (nu,nu-1,nu+1,nu+3,y,y-1,H,k,k-1,k+1,k*k+2*k-1,2*k-k*k+1,
            nu*y*y-1,1-y*v,v*v-nu,v-1,(y+1)*v-y*nu-1)


@cache
def phase_factor(i, max_i, w, max_w):
    nu,y,v,H,k = RING.gens()
    c = k*k-1
    return (2*k-c)**i*c**(max_i-i)*2**w*(1-y*v)**(max_w-w)


def specialize(poly):
    """Use theta=nu*y², L=Hy/2, P=0, X=(2k-c)/c, W=2/(1-yv)."""
    terms = {m:q for m,q in poly.to_dict().items() if m[3] == 0}
    zero = RING.constant(0)
    if not terms:
        return zero
    max_i = max(m[4] for m in terms)
    max_w = max(m[5] for m in terms)
    groups = {}
    for (a,b,h,_,i,w,e),q in terms.items():
        groups.setdefault((i,w), {})[(a,2*a+b+h,0,h,e)] = q/2**h
    out = sum((RING.from_dict(coeffs)*phase_factor(i,max_i,w,max_w)
               for (i,w),coeffs in groups.items()), zero)
    return normalize(out,chart_units())


def sources():
    original,gamma_pair = parity_rows()
    result = []
    for row in original:
        q = specialize(row)
        if q and q not in result:
            result.append(q)
    assert len(result) == 20
    gamma,odd = map(specialize,gamma_pair)
    assert not odd and gamma
    return result,chart_units()+(gamma,)


def check():
    rows,units = sources()
    with gzip.open(CERT, "rt") as stream:
        cert = json.load(stream)
    end,counts = replay(cert,RING,units,rows)
    assert end == 1 and sum(counts.values()) == 2067
    print("PASS unrestricted M=0 exclusion",dict(counts))


if __name__ == "__main__":
    check()
