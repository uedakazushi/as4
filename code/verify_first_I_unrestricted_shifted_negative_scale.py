"""Exclude V=-1 on the entire shifted ratio curve j=2-k by native resultants."""
from functools import reduce
from itertools import combinations
from math import gcd, lcm

from flint import fmpq_mpoly_ctx, fmpq_poly, fmpz, fmpz_poly, nmod_mpoly_ctx, nmod_poly

from exact_number_field_polynomial import NumberFieldPolynomial
from first_I_direct290_phase_parity_rows import normalize
from first_I_direct297_shift_endpoint_rows import ENDPOINT, phase_sources

Q = fmpq_mpoly_ctx.get(("a","h","x","G"))
a,h,x,G = Q.gens()
zero,one = Q.constant(0),Q.constant(1)
A,B,V,X,k = ENDPOINT.gens()
j = 2-k
ak,bk = k*k-1,k*k-2*k-1
aj,bj = j*j-1,j*j-2*j-1
delta = A*A-4*B
D = V*V-V*A+B
R = k*(aj*X+B*bj)-V*B*j*(ak*X+bk)
R3 = k*(aj*X+B*bj)-V**3*j*(ak*X+bk)
N = 3*D*R+delta*R3
endpoint_units = (B,X,k,k-1,k+1,k-2,k-3,ak+2*k,aj+2*j,bk,bj,delta,D,X*X+A*X+B,
                  2*X+A,X+V,X*V+B,X+1,X+B,V*V-B,ak*X+bk,aj*X+B*bj,R,R3,
                  2*V-A,2*B-V*A,N,N-D*R,N+D*R)


def unit_factors(polys):
    factors = []
    for p in polys:
        q = normalize(p,factors)
        assert q
        for f,_ in q.factor()[1]:
            if f not in factors:
                factors.append(f)
    return factors


def cover(q):
    # Here the fourth slot temporarily denotes z=k-1, before G=z^2.
    q = q.subs({"V":-1})
    terms = q.to_dict()
    if not terms:
        return zero
    bound = max(i+j+l for i,j,_,l,_ in terms)
    blocks = {}
    for (i,j,_,l,e),c in terms.items():
        key = i,j,l
        blocks[key] = blocks.get(key,zero)+c*(1+G)**e
    return sum((v*(2*G*a)**i*(h*G+1)**j*(2*G*x)**l*(h*G-1)**(bound-i-j-l)
                for (i,j,l),v in blocks.items()),zero)


def parity(q,sign):
    return Q.from_dict({(i,j,x,g//2):c for (i,j,x,g),c in q.to_dict().items() if g%2==sign})


def source_rows():
    cu = unit_factors([G,h*G-1,h*G+1]+[cover(q) for q in endpoint_units])
    values = []
    for q in cu:
        product = q*q.compose(a,h,x,-G)
        assert not parity(product,1)
        values.append(parity(product,0))
    units = unit_factors(values)
    source = phase_sources(("a1",0,1))
    def descend(q):
        restricted = normalize(cover(q),cu)
        return [normalize(parity(restricted,t),units) for t in (0,1)]
    lines = descend(source["a1"][1])
    quadrics = [descend(source[0][1])[0],*descend(source[1][1])]
    assert all(q.degrees()[0]==1 for q in lines)
    return lines,quadrics,units


def substitute_a(q,ct,lm):
    blocks = {}
    for (i,j,l,e),c in q.to_dict().items():
        blocks.setdefault(i,{})[0,j,l,e] = c
    degree = max(blocks)
    return sum((Q.from_dict(terms)*ct**i*lm**(degree-i) for i,terms in blocks.items()),zero)


def project(lines,quadrics,units):
    first,second = lines
    fixed = [q for q in units if q.degrees()[0]==0]
    plane_units = [q for q in fixed if q.degrees()[1]==0]
    scalar_units = [q for q in plane_units if q.degrees()[2]==0]
    q0 = normalize(first.resultant(second,0),fixed)
    restrictions = []
    outputs = []
    for pivot in (first,second,first+second):
        lm,ct = pivot.derivative(0),-pivot.subs({"a":0})
        exception = normalize(lm.resultant(ct,1),plane_units)
        restrictions.append(exception)
        # Off the exceptional projected curve, lm cannot vanish at a solution.
        opened = unit_factors(fixed+[lm]+[substitute_a(q,ct,lm) for q in units])
        plane = [q for q in opened if q.degrees()[1]==0]
        row = []
        for source,power in zip(quadrics,(3,2,2)):
            graph = normalize(substitute_a(source,ct,lm),opened)
            value = normalize(q0.resultant(graph,1),plane)
            residual,rem = divmod(value,exception**power)
            assert not rem
            row.append(residual/residual.leading_coefficient())
        outputs.append(row)
    assert outputs[0]==outputs[1]==outputs[2]
    # Every (x,G) on the physical open avoids at least one exceptional curve.
    rs = [normalize(f.resultant(q,2),scalar_units) for f,q in combinations(restrictions,2)]
    assert reduce(lambda f,q:f.gcd(q),rs).is_constant()
    assert [q.degrees()[2:] for q in outputs[0]]==[(31,62),(23,50),(23,47)]
    return outputs[0]


def integral(q):
    coeff = q.to_dict()
    den = lcm(*(int(c.q) for c in coeff.values()))
    values = {(int(i),int(j)):int(c.p)*den//int(c.q) for (_,_,i,j),c in coeff.items()}
    content = gcd(*map(abs,values.values()))
    return {m:c//content for m,c in values.items()}


def modular_resultant(first,second,prime):
    ring = nmod_mpoly_ctx.get(("x","G"),prime)
    rows = [ring.from_dict({m:c%prime for m,c in q.items()}) for q in (first,second)]
    assert all(q.degrees()[0]==max(i for i,_ in src) for q,src in zip(rows,(first,second)))
    result = rows[0].resultant(rows[1],0)
    assert result
    values = [0]*(int(result.degrees()[1])+1)
    for (i,j),c in result.to_dict().items():
        assert i==0
        values[int(j)] = int(c)
    return values


def exact_resultant(first,second):
    d,e = [max(i for i,_ in q) for q in (first,second)]
    m,n = [max(j for _,j in q) for q in (first,second)]
    # Expansion of the Sylvester determinant bounds its entire coefficient mass.
    bound = sum(abs(c) for c in first.values())**e * sum(abs(c) for c in second.values())**d
    product = 1
    residues = [0]*(d*n+e*m+1)
    prime = 2**57+17
    while product<=2*bound:
        prime += 2
        while not fmpz(prime).is_prime():
            prime += 2
        image = modular_resultant(first,second,prime)
        inverse = pow(product%prime,-1,prime)
        image += [0]*(len(residues)-len(image))
        residues = [v+product*((((r-v)%prime)*inverse)%prime) for r,v in zip(image,residues)]
        product *= prime
    result = fmpz_poly([r if 2*r<product else r-product for r in residues])
    assert result
    return result//result.content()


def field_poly(q,variable,field,scalar):
    q = q%scalar
    coeffs = q.to_dict()
    out = []
    for i in range(int(q.degrees()[variable])+1):
        values = []
        for j in range(field.q.degree()):
            index = [0,0,0,j]
            index[variable] = i
            values.append(coeffs.get(tuple(index),0))
        out.append(fmpq_poly(values))
    return field.trim(out)


def closed(outputs,lines,quadrics,units):
    H14,H18,H19 = map(integral,outputs)
    result = exact_resultant(H18,H19)
    z = fmpz_poly([0,1])
    factors = [z,z-1,z-2,z-4,3*z-4,3*z*z+5*z-4,2*z**3-17*z*z+20*z-4]
    powers = []
    for factor in factors:
        exponent = 0
        while not result%factor:
            result //= factor
            exponent += 1
        powers.append(exponent)
    assert powers==[337,6,237,32,6,1,1]
    prime = 65537
    w = nmod_poly([int(c)%prime for c in result.coeffs()],prime)
    assert w.degree()==result.degree()==1480
    other = nmod_poly(modular_resultant(H18,H14,prime),prime)
    assert w.gcd(other).degree()==0

    for d in factors[4:]:
        field = NumberFieldPolynomial(fmpq_poly(d.coeffs())/d.leading_coefficient())
        scalar = sum((c*G**i for i,c in enumerate(d.coeffs())),zero)
        xs = reduce(field.gcd,[field_poly(q,2,field,scalar) for q in outputs])
        if d.degree()!=2:
            assert xs==[fmpq_poly([1])]
            continue
        unit = fmpq_poly([1])
        assert xs==[fmpq_poly([-4,1])/16,unit]
        point_x = (4-G)/16
        tests = [lines[0].resultant(lines[1],0)]
        tests += [line.resultant(quadrics[1],0) for line in lines]
        sources = [field_poly(q.compose(a,h,point_x,G),1,field,scalar) for q in tests]
        hs = reduce(field.gcd,sources)
        assert hs==[-fmpq_poly([8,5])/8,unit]
        forbidden = h*h*G*G-2*h*h*G-2*h*x*G*G-2*x*G*G+4*x*G-G+2
        reciprocal = cover(R)
        assert forbidden in units and not parity(reciprocal*reciprocal.compose(a,h,x,-G),0)%forbidden
        assert not forbidden.compose(a,(8+5*G)/8,point_x,G)%scalar


if __name__=="__main__":
    lines,quadrics,units = source_rows()
    equations = project(lines,quadrics,units)
    closed(equations,lines,quadrics,units)
    print("PASS j=2-k nonreciprocal V=-1: three native projections and all exact scalar fibers empty")
