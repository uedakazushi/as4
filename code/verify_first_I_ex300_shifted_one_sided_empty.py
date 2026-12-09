"""Native Gaussian certificate excluding the additive one-sided endpoint chart."""
from collections import Counter
from functools import cache
from pathlib import Path
import gzip
import json

from flint import fmpq

import verify_first_I_diagonal_direct294_two_ratio_curves as aff
import verify_first_I_strategy293_equal_ratios_empty as old
from first_I_ex299_one_sided_endpoint_sources import (
    A,B,V,X,k,BASE,R,UNITS,IMOD,ZERO,ONE,conjugate,endpoint_parts,mul,norm,
)
from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_ex296_shifted_one_sided_open_curve import system as affine_frame

CERT = Path(__file__).resolve().parents[1]/"certificates/first_I_ex300_shifted_one_sided_empty.json.gz"


def native_rows():
    n,L,l,s,r,H,K,d = old.R.gens()
    _,_,vector = affine_frame()
    n0,L0,l0,den = vector
    base = lambda p: BASE.from_dict({m[3:]:c for m,c in p.to_dict().items()})
    closed = [s,r,H,K,d,K-1,K+1,K-2,K-3,s-1,s+1,H-1,r-1,
              s-r*H,s-r,s-H,r*H-1,s-r*r*H]
    endpoint_units = old.endpoint_gates + (K-1,K+1,K-2,K-3)
    src = aff.projected_forms()
    lifted = []
    for j in (1,5):
        joint = aff.chart(src[j]).compose(n,L,l,s,r,H,K,2-K,d)
        group = old.coeffs(old.root2(old.strip(joint,closed)),(0,1,2))
        high = max(sum(m) for m in group)
        eq = sum((p*n0**a*L0**b*l0**e*den**(high-a-b-e)
                  for (a,b,e),p in group.items()),old.zero)
        lifted.append(base(old.strip(eq,endpoint_units)))

    s,r,p,K,d = BASE.gens()
    n0,L0,den = map(base,(n0,L0,den))
    ell = L0+(r+1)*den
    M = r*n0-(r*r+r+1)*den
    E = (s-r)*M+r*(s-1)*ell
    phase_units = [s,r,p,d,K,K-1,K+1,K-2,K-3,K*K+2*K-1,(2-K)**2+2*(2-K)-1,
                   s-1,s+1,r-1,p-1,r-s,p*s-1,r-p,r*p-1,r-s*p,den,M,E,ell]
    raw,_ = original_data()

    @cache
    def weight(a,b,cap):
        return n0**a*ell**b*den**(cap-a-b)

    def pullback(source):
        cap = max(m[0]+m[3] for m in source.monoms())
        blocks = [{},{}]
        for (a,s,r,b,d,z,Y,k),c in source.to_dict().items():
            group = blocks[Y].setdefault((a,b),{})
            m = (s,r,z,k,d+z)
            group[m] = group.get(m,0)+c
        c0,c1 = [sum((BASE.from_dict(group)*weight(a,b,cap)
                      for (a,b),group in bag.items()),BASE.constant(0)) for bag in blocks]
        g = c0.gcd(c1)
        assert all(any(not unit % h for unit in phase_units) for h,_ in g.factor()[1])
        return c0//g,c1//g

    x,y = pullback(raw[10])
    for j in (1,0,2):
        a,b = pullback(raw[j])
        g = y.gcd(b)
        lifted.append(old.strip((y//g)*a-(b//g)*x,phase_units))
    # Each row and its true J-reflection supply two signed parts. Nil exchange
    # supplies the two counterparts at j=2-i before specialization.
    return [q for base_row in lifted for part in endpoint_parts(base_row) for q in part]


def gaussian_monic(f):
    assert f
    m = max(x[:4] for x in f.monoms())
    cs = f.to_dict()
    a,b = cs.get(m+(0,),0),cs.get(m+(1,),0)
    return mul(f,(a-b*k)/(a*a+b*b))


def check():
    with gzip.open(CERT,"rt") as stream:
        trace = json.load(stream)
    inputs = native_rows()
    assert len(inputs) == 20
    nodes = []
    used_units = set()
    for op,parents,extra,weights in trace:
        if op == "input":
            value = inputs[extra]
        elif op == "mul":
            value = mul(nodes[parents[0]],(A,B,V,X)[extra])
        elif op == "div":
            u = UNITS[extra]
            used_units.add(extra)
            value,rem = divmod(mul(nodes[parents[0]],conjugate(u)),norm(u))
            assert not rem and mul(value,u) == nodes[parents[0]]
        else:
            assert op == "lin" and len(weights) == len(parents)
            value = sum((mul(nodes[j],fmpq(a)+fmpq(b)*k)
                         for j,(a,b) in zip(parents,weights)),ZERO)
        nodes.append(gaussian_monic(value))
    assert nodes[-1] == ONE
    assert used_units == {0,1,2,3,5,9,10,11,14}
    assert Counter(row[0] for row in trace) == {"input":20,"mul":29,"lin":59,"div":57}
    print("PASS. Additive one-sided AS locus empty by a 165-node Gaussian unit identity")


if __name__ == "__main__":
    check()
