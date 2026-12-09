#!/usr/bin/env python3
"""Exclude every common direction at infinity for a reflected fixed-(s,r) fiber."""
import hashlib
import math
import resource
import signal
from fractions import Fraction

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpz, fmpz_mpoly_ctx, nmod_mpoly_ctx, nmod_poly

from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_infinity_parent_dimension_one import CERT


Z = fmpz_mpoly_ctx.get(('s','r','t'))
S, R, T = Z.gens()
TOP_SHA256 = '4f730ee4db230fd3cf93e436fbc1f6a3302bdbdffe8a8d75af3619f5b91d8073'
PRIME = 65537


def integer_forms():
    assert hashlib.sha256((ROOT / CERT).read_bytes()).hexdigest() == TOP_SHA256
    c = fmpq_mpoly_ctx.get(('s','r','t','k'))
    forms = []
    for expression in archive(CERT)['normalized_top_forms']:
        terms = fmpq_mpoly(expression,c).to_dict()
        den = math.lcm(*(int(v.q) for v in terms.values()))
        forms.append([{(i,j,t): int(v*den) for (i,j,t,h),v in terms.items() if h == k}
                      for k in range(2)])
    return forms


def split_primes():
    value = 2**59 + 7
    while True:
        if fmpz(value).is_prime():
            yield value
        value += 8


def modular_resultants(forms, prime):
    # At primes 7 modulo 8 the two embeddings determine both integral components.
    root = pow(2,(prime+1)//4,prime)
    assert root*root % prime == 2
    roots = ((root-1) % prime, (-root-1) % prime)
    ctx = nmod_mpoly_ctx.get(('s','r','t'),prime)
    input_pairs = [[ctx.from_dict({m: v % prime for m,v in d.items()}) for d in row] for row in forms]
    images = []
    for k in roots:
        polys = [a+k*b for a,b in input_pairs]
        assert [int(f.degrees()[2]) for f in polys] == [8,8,11]
        images.append([polys[0].resultant(g,2).to_dict() for g in polys[1:]])
    inverse = pow(roots[0]-roots[1],-1,prime)
    result = []
    for first,second in zip(*images):
        a,b = {},{}
        for m in first.keys() | second.keys():
            v = (int(first.get(m,0))-int(second.get(m,0))) * inverse % prime
            a[m] = (int(first.get(m,0))-roots[0]*v) % prime
            b[m] = v
        result.extend((a,b))
    return result


def exact_resultants(forms):
    norms = [sum(abs(v) for v in a.values()) + 3*sum(abs(v) for v in b.values()) for a,b in forms]
    bound = max(math.factorial(8+d)*norms[0]**d*norms[i]**8 for i,d in ((1,8),(2,11)))
    assert bound.bit_length() == 1583
    coeffs = [{},{},{},{}]
    modulus = 1
    for prime in split_primes():
        images = modular_resultants(forms,prime)
        inverse = pow(modulus,-1,prime)
        for old,image in zip(coeffs,images):
            for m in old.keys() | image.keys():
                v = old.get(m,0)
                old[m] = v + modulus*((image.get(m,0)-v)*inverse % prime)
        modulus *= prime
        if modulus > 2*bound:
            break
    assert modulus.bit_length() == 1594
    return [Z.from_dict({m: v if v <= modulus//2 else v-modulus for m,v in q.items()}) for q in coeffs]


def normalized(polys):
    result = []
    for index,expected,degree in ((0,(6,6,1,1,4,0,6),(103,52,0)),(2,(10,9,0,1,4,0,9),(139,72,0))):
        a,b = polys[index:index+2]
        content = a.content().gcd(b.content())
        a,b = a//content,b//content
        for g,e in zip((S,S-1,S+1,R,R-1,R+1,S-R),expected):
            divisor = g**e
            assert not a % divisor and not b % divisor
            a,b = a//divisor,b//divisor
            assert a % g or b % g
        assert a.degrees() == b.degrees() == degree
        result.append((a,b))
    return result


def positive_slopes(terms):
    orders = {}
    for y,x,_ in terms:
        x,y = int(x),int(y)
        orders[x] = min(y,orders.get(x,y))
    hull = []
    for x,y in sorted(orders.items()):
        while len(hull) > 1:
            a,b = hull[-2]
            c,d = hull[-1]
            if (y-d)*(c-a) > (d-b)*(x-c):
                break
            hull.pop()
        hull.append((x,y))
    assert hull[0][0] == 0
    return [(Fraction(y-v,u-x),u-x) for (x,y),(u,v) in zip(hull,hull[1:]) if y > v]


def check_polygons(forms):
    expected = {
        0: ([(1,51)],[(1,68)],3468),
        1: ([(3,1),(2,2),(1,21)],[(3,1),(1,34)],844),
        -1: ([(2,1),(1,4)],[(1,9)],45),
        'infinity': ([(1,51)],[(1,68)],3468),
    }
    for point,(want0,want1,target) in expected.items():
        slopes = []
        for pair in forms:
            terms = set()
            for g in pair:
                ds,dr,_ = g.degrees()
                if point == 'infinity':
                    terms.update((ds-i,dr-j,0) for i,j,_ in g.to_dict())
                elif point == 0:
                    terms.update(g.to_dict())
                else:
                    terms.update(g.compose(S+point,R+1,T).to_dict())
            slopes.append(positive_slopes(terms))
        assert slopes == [want0,want1]
        assert sum(min(a,b)*i*j for a,i in slopes[0] for b,j in slopes[1]) == target


def reciprocal(forms):
    k = 4079
    assert (k*k+2*k-1) % PRIME == 0
    ctx = nmod_mpoly_ctx.get(('s','r','t'),PRIME)
    polys = []
    for a,b in forms:
        d = a.to_dict()
        for m,v in b.to_dict().items():
            d[m] = d.get(m,0) + k*v
        polys.append(ctx.from_dict({m: int(v) % PRIME for m,v in d.items()}))
    assert [g.degrees() for g in polys] == [(103,52,0),(139,72,0)]
    e = polys[0].resultant(polys[1],1)
    assert e.degrees() == (11176,0,0)
    coeffs = e.to_dict()
    f = nmod_poly([int(coeffs.get((j,0,0),0)) for j in range(11177)],PRIME)
    x = nmod_poly([0,1],PRIME)
    q, rem = divmod(f,x**3468*(x-1)**844*(x+1)**45)
    assert not rem and q.degree() == 6819 and q[0]
    assert 103*72+139*52-3468-3468-844-45 == 6819
    assert q.gcd(q.reverse(degree=6819)).degree() == 0


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    data = normalized(exact_resultants(integer_forms()))
    check_polygons(data)
    reciprocal(data)
    print('PASS exact split-prime reconstruction, four true Newton bounds and degree-6819 reciprocal gcd 1')


if __name__ == '__main__':
    main()
