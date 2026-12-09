"""All shifted actual ratios satisfy (k*j)^2+1=0 off reciprocal parents."""
from collections import Counter
from pathlib import Path
import json
import gzip

from flint import fmpq, fmpq_poly

from first_I_direct297_shift_endpoint_rows import ENDPOINT,phase_sources
from verify_first_I_strategy293_equal_ratios_empty import strip

A,B,V,X,k = ENDPOINT.gens()
ZERO = ENDPOINT.constant(0)
ONE = ENDPOINT.constant(1)
j = 2-k
c,d = k*k-1,j*j-1
qk,qj = c-2*k,d-2*j
N = k*(d*X+B*qj)-V**3*j*(c*X+qk)
C0 = k*(d*X+B*qj)-V*B*j*(c*X+qk)
UNITS = [B,V,X,A*A-4*B,V*V-A*V+B,X*X+A*X+B,2*X+A,X+V,X*V+B,
         X+1,X+B,V*V-B,N,C0,c*X+qk,d*X+B*qj]
CERT = Path(__file__).resolve().parents[1]/"certificates/first_I_ex304_shifted_ratio_product.json.gz"


def swapped(f):
    """The nil exchange acts by (A/B,1/B,1/V,X/B,2-k)."""
    terms = f.to_dict()
    high_b = max(a+b+x for a,b,v,x,e in terms)
    high_v = f.degrees()[2]
    groups = {}
    for (a,b,v,x,e),co in terms.items():
        groups.setdefault(e,{})[a,high_b-a-b-x,high_v-v,x,0] = co
    return sum((ENDPOINT.from_dict(row)*(2-k)**e for e,row in groups.items()),ZERO)


def sources():
    indices = ("a1","a5",1,0,2)
    native = phase_sources(indices)
    out = []
    for i in indices:
        for f in native[i]:
            for h in (f,swapped(f)):
                q = strip(h,UNITS)
                if q and q not in out:
                    out.append(q)
    return out


def univariate(poly):
    return fmpq_poly([fmpq(x) for x in poly])


def embed(f):
    return ENDPOINT.from_dict({(0,0,0,0,i):c for i,c in enumerate(f.coeffs()) if c})


def exact_division(child,gate):
    # Pseudodivision over Q[k] permits a polynomial leading coefficient of
    # the gate. Only the gate is cancelled at the physical point.
    terms = gate.to_dict()
    leading = max(m[:4] for m in terms)
    coeff = ENDPOINT.from_dict({(0,0,0,0,m[4]):c for m,c in terms.items() if m[:4]==leading})
    if coeff.degrees()[4] > 0:
        axis = next(j for j,h in enumerate(leading) if h)
        child *= coeff**(child.degrees()[axis]//leading[axis]+1)
    q,rem = divmod(child,gate)
    assert not rem and q*gate==child
    return q


def check():
    with gzip.open(CERT,"rt") as stream:
        tape = json.load(stream)
    original = sources()
    nodes = []
    obstruction = fmpq_poly([1])
    used = set()
    for op,parents,extra,weights,content in tape:
        if op=="input":
            value = original[extra]
        elif op=="mul":
            value = nodes[parents[0]]*(A,B,V,X)[extra]
        elif op=="div":
            used.add(extra)
            value = exact_division(nodes[parents[0]],UNITS[extra])
        else:
            assert op=="lin" and len(parents)==len(weights)
            value = sum((nodes[j]*embed(univariate(w)) for j,w in zip(parents,weights)),ZERO)
        content = univariate(content)
        assert content and content.leading_coefficient()==1
        if content.degree():
            factor = embed(content)
            value,rem = divmod(value,factor)
            assert not rem
            obstruction = obstruction*(content//obstruction.gcd(content))
        assert value
        nodes.append(value/value.leading_coefficient())
    assert len(tape)==161 and nodes[-1]==ONE
    assert used=={0,1,2,3,5,9,10,11,14}
    radical = obstruction//obstruction.gcd(obstruction.derivative())
    assert radical.degree()==408
    t = fmpq_poly([0,1])
    expected = t*(t+1)*(t-1)*(t-2)*(t-3)*(t*t-2*t-1)*((t*t-2*t)**2+1)
    assert radical.gcd(radical(2-t))==expected
    print("PASS. The reflected degree-408 obstruction forces (k*j)^2=-1 on the additive branch")


if __name__=="__main__":
    check()
