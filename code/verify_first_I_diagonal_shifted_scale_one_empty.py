"""Exclude the common scale V=1 on the entire j=2-k ratio branch."""
from collections import defaultdict
from functools import reduce

from flint import fmpq_mpoly_ctx, fmpq_poly

from exact_number_field_polynomial import NumberFieldPolynomial

R = fmpq_mpoly_ctx.get(("A","B","V","X","k"))
a,b,v,x,K = R.gens()
one, zero = R.constant(1), R.constant(0)


def monic(p):
    return p/p.leading_coefficient() if p else p


def strip(p, gates):
    if not p:
        return p
    for gate in gates:
        if gate.is_constant():
            continue
        while not p % gate:
            p //= gate
    return monic(p)


def original_units():
    # Endpoint units for V=1, Aa!=1 on the shifted ratio branch.
    return (b,x,a*a-4*b,1-a+b,x*x+a*x+b,2*x+a,x+1,x+b,1-b,
            K,K-1,K+1,K-2,K-3,K*K-2*K-1,K*K+2*K-1,(2-K)**2+2*(2-K)-1)


def descend(source):
    """Put z=k_old-1 and descend its two parities to K=z^2."""
    p = strip(source.compose(a,b,one,x,K), original_units())
    if not p:
        return []
    degree = max(i+j+l for i,j,_,l,_ in p.monoms())
    terms = defaultdict(dict)
    for (i,j,V,l,e),co in p.to_dict().items():
        assert not V
        terms[i,j,l][0,0,0,0,e] = co
    value = zero
    for (i,j,l),coeff in terms.items():
        shifted = R.from_dict(coeff).compose(a,b,v,x,K+1)
        value += shifted*(2*K*a)**i*(K*b+1)**j*(2*K*x)**l*(K*b-1)**(degree-i-j-l)
    output = []
    units = (K,x,K*b*b-1,K-1,K-4,K*a*a-K*b*b+1)
    for parity in (0,1):
        part = R.from_dict({(i,j,V,l,e//2):co for (i,j,V,l,e),co in value.to_dict().items()
                            if e % 2 == parity})
        if part:
            output.append(strip(part, units))
    return output


def substitute(p, slot, numerator, denominator):
    if not p:
        return p
    blocks = defaultdict(dict)
    for mon,co in p.to_dict().items():
        index = list(mon)
        e = index[slot]
        index[slot] = 0
        blocks[e][tuple(index)] = co
    degree = max(blocks)
    value = sum((R.from_dict(vals)*numerator**e*denominator**(degree-e)
                 for e,vals in blocks.items()),zero)
    return strip(value, (K,x,K-1,K-2,K-4))


def check(matching, quadratic_pairs):
    even, odd = [descend(p) for p in matching]
    assert len(even) == len(odd) == 2 and all(q.degrees()[0]==1 for q in odd)
    y = b+2*x
    gates = (K,x,K-2,K*y*y-1)
    assert strip(odd[0].resultant(odd[1],0),gates) == monic((y+1)*(K*y+2))
    physical = [q for pair in quadratic_pairs for p in pair for q in descend(p)]

    for case,(bn,bd) in enumerate(((-2*x-1,one),(-2*x*K-2,K))):
        joint = [substitute(p,1,bn,bd) for p in even+odd]
        common = reduce(lambda p,q:p.gcd(q), joint)
        assert common.degrees()[0] == 1
        if case == 0:
            first, second = [p//common for p in joint[2:]]
            assert strip(first.resultant(second,3),(K-1,K-2)) == one
        else:
            assert any((p//common).is_constant() for p in joint)
        slope = common.derivative(0)
        constant = common.compose(zero,b,v,x,K)
        exception = strip(slope.resultant(constant,3),(K,K-2,K-4))
        if case == 0:
            assert exception == one
        else:
            assert exception == (K*K-2)**2
            assert strip(slope % (K*K-2),(x,K-2)) == one
        restricted = []
        for p in physical:
            q = substitute(substitute(p,1,bn,bd),0,-constant,slope)
            if q:
                restricted.append(q)
        first = restricted[0]
        projection = reduce(lambda p,q:p.gcd(q),
                            [first.resultant(q,3) for q in restricted[1:]])
        residual = strip(projection,(K,K-2,K-4))
        if case == 0:
            assert residual == one
        else:
            assert residual == K*K-2
            field = NumberFieldPolynomial(fmpq_poly([-2,0,1]))
            rows = []
            for q in restricted:
                data = (q % residual).to_dict()
                rows.append(field.trim([fmpq_poly([data.get((0,0,0,i,e),0) for e in range(2)])
                                        for i in range(q.degrees()[3]+1)]))
            assert len(reduce(field.gcd,rows)) == 1


if __name__ == "__main__":
    from first_I_direct297_shift_endpoint_rows import phase_sources
    source = phase_sources(("a1",1,2))
    check(source["a1"], [source[1],source[2]])
    print("PASS global j=2-k scale V=1 empty: two source sections and a quadratic residue field")
