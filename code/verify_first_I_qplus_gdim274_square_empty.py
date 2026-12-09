#!/usr/bin/env python3
"""Exclude s=r² using certified CRT, boundary orders and the true reciprocal constraint."""
import hashlib
import math
import resource
import signal
import time

from flint import fmpz, nmod_mpoly_ctx, nmod_poly
from first_I_qplus_gdim274_square_source import exact_forms
from verify_first_I_qplus_gdim269_diagonal_empty import (
    archive, BASE, PINS, ROOT, CTX, N, R, L, polygon, primitive,
)


def coefficient_norm(pair):
    a,b = pair
    return sum(abs(int(c)) for c in a.coeffs()) + 3*sum(abs(int(c)) for c in b.coeffs())


def projection(first, second, expected_bits, expected_factors, phase):
    d,e = int(first[0].degrees()[2]),int(second[0].degrees()[2])
    bound = math.factorial(d+e)*coefficient_norm(first)**e*coefficient_norm(second)**d
    assert bound.bit_length() == expected_bits
    source = [[{tuple(map(int,m)):int(v) for m,v in q.to_dict().items()} for q in pair] for pair in (first,second)]
    modulus = 1
    coefficients = {}
    p = 2**62-1
    step = 0
    while modulus <= 2*bound:
        if step % 4 == 0:
            phase(f'degree {d+e} Sylvester CRT primes {step+1} to {step+4}')
        step += 1
        while not fmpz(p).is_prime():
            p -= 8
        k = pow(2,(p+1)//4,p)-1
        kc = (-2-k)%p
        assert (k*k+2*k-1)%p == 0 and k != kc
        ctx = nmod_mpoly_ctx.get(('n','r','ell'),p)
        images = []
        for root in (k,kc):
            forms = []
            for a,b in source:
                terms = {m:(a.get(m,0)+root*b.get(m,0))%p for m in a.keys() | b.keys()}
                forms.append(ctx.from_dict(terms))
            assert [q.degrees()[2] for q in forms] == [d,e]
            result = forms[0].resultant(forms[1],2)
            images.append({tuple(map(int,m)):int(v) for m,v in result.to_dict().items()})
        h0,h1 = images
        inv_delta,inv_modulus = pow((k-kc)%p,-1,p),pow(modulus,-1,p)
        for key in coefficients.keys() | h0.keys() | h1.keys():
            b = (h0.get(key,0)-h1.get(key,0))*inv_delta%p
            a = (h0.get(key,0)-k*b)%p
            c,t = coefficients.get(key,(0,0))
            coefficients[key] = c+modulus*((a-c)*inv_modulus%p),t+modulus*((b-t)*inv_modulus%p)
        assert 2*len(coefficients) < 100000
        modulus *= p
        p -= 8
    phase(f'degree {d+e} CRT decoding and exact division')
    pair = []
    for i in (0,1):
        signed = {m:(v[i] if 2*v[i]<modulus else v[i]-modulus) for m,v in coefficients.items()}
        assert max(abs(v) for v in signed.values()) <= bound
        pair.append(CTX.from_dict(signed))
    a,b = primitive(*pair)
    for divisor,order in zip((N*R-R**2-R-1,R,R-1,R+1,R**2+1),expected_factors,strict=True):
        gate = divisor**order
        a,s = divmod(a,gate)
        b,t = divmod(b,gate)
        assert not s and not t
    return a,b


def slopes(forms, point, shift):
    result = []
    for pair in forms:
        d,e,_ = pair[0].degrees()
        assert pair[1].degrees() == (d,e,0)
        support = set()
        for f in pair:
            if point is None:
                support.update((i,e-j,l) for i,j,l in f.to_dict())
            elif point == 0:
                support.update((d-i,j,l) for i,j,l in f.to_dict())
            else:
                support.update(f.compose(N+shift,R+point,L).to_dict())
        result.append(polygon(support))
    return result


def root_difference_bound(polygons, positive_only=False):
    (a,u,p),(b,v,q) = polygons
    if positive_only:
        return sum(min(x,y)*i*j for x,i in p for y,j in q if x>0 and y>0)
    return u*b+v*a+sum(min(x,y)*i*j for x,i in p for y,j in q)


def multiply(x,y):
    a,b = x
    c,d = y
    return a*c+b*d,a*d+b*c-2*b*d


def angular_multiplicity(pair, twice_center, m):
    # In the chart t=1/r, u=n/r, clear the smallest t order.  Inspect
    # just the Taylor coefficients of total order <m and that of (u-c)^m.
    a,b = (q.to_dict() for q in pair)
    keys = a.keys() | b.keys()
    degree = max(int(i) for i,j,l in keys)
    weight = max(int(i+j) for i,j,l in keys)
    powers = [(1,0)]
    for _ in range(degree):
        powers.append(multiply(powers[-1],twice_center))
    terms = {}
    for key in keys:
        i,j,_ = map(int,key)
        h = weight-i-j
        if h > m:
            continue
        co = int(a.get(key,0)),int(b.get(key,0))
        for v in range(min(i,m-h)+1):
            t = i-v
            x,y = multiply(co,powers[t])
            scale = math.comb(i,v)*2**(degree-t)
            c,d = terms.get((v,h),(0,0))
            terms[v,h] = c+scale*x,d+scale*y
    assert all(not a and not b for (u,v),(a,b) in terms.items() if u+v<m)
    assert terms.get((m,0),(0,0)) != (0,0)


def final_projection(f,g):
    p,k = 65537,4079
    ctx = nmod_mpoly_ctx.get(('n','r'),p)
    def reduce(pair):
        a,b = pair
        return ctx.from_dict({(i,j):int(c)%p for (i,j,_),c in (a+k*b).to_dict().items()})
    ff,gg = reduce(f),reduce(g)
    assert (ff.degrees(),gg.degrees()) == ((44,206),(76,296))
    result = ff.resultant(gg,0)
    data = result.to_dict()
    assert result.degrees() == (0,26120)
    x = nmod_poly([0,1],p)
    h = nmod_poly([int(data.get((0,i),0)) for i in range(26121)],p)
    q,rem = divmod(h,x**2287*(x-1)**2389*(x+1)**2110)
    assert not rem and q.degree() == 19334 and q[0] and q.leading_coefficient()
    assert q.gcd(q.reverse(degree=19334)).degree() == 0


def main():
    start = time.monotonic()
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    current, label = start, 'source decoding'
    def phase(next_label):
        nonlocal current,label
        now = time.monotonic()
        print(f'{label}: {now-current:.3f}s',flush=True)
        remaining = math.floor(start+600-now)
        assert remaining > 0
        signal.alarm(min(120,remaining))
        current,label = now,next_label
    signal.alarm(120)
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest() == PINS[BASE]
    packet = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    a,b,c = exact_forms(packet['actual_original_physical_closed_Q'],phase)
    f = projection(a,b,893,(20,15,0,6,1),phase)
    g = projection(a,c,1128,(20,23,0,9,0),phase)
    assert (f[0].degrees(),g[0].degrees()) == ((44,206,0),(76,296,0))
    phase('exact boundary polygons')
    forms = (f,g)
    checks = [(0,0,False,2287),(1,3,False,2389),(-1,-1,False,2088),
              (-1,3,True,22),(None,0,False,2542)]
    for point,shift,positive,expected in checks:
        assert root_difference_bound(slopes(forms,point,shift),positive) == expected
    phase('exact angular jets')
    for pair,m in ((f,2),(g,1)):
        angular_multiplicity(pair,(2,0),m)
        angular_multiplicity(pair,(1,-1),4)
    assert 206*76+296*44-(2542+2*1+4*4)-2287-2389-(2088+22) == 19334
    phase('scalar reciprocal resultant')
    final_projection(f,g)
    phase('complete')
    assert time.monotonic()-start < 600
    print('PASS general qplus square locus AS empty, bounds 2287,2389,2110,2560, degree 19334 and reciprocal gcd zero')


if __name__ == '__main__':
    main()
