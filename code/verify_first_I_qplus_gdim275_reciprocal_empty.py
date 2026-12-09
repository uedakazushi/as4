#!/usr/bin/env python3
"""Exclude the entire general qplus reciprocal locus sr=1 from the native minors."""
import hashlib
import math
import resource
import signal
import time
from collections import defaultdict

from flint import fmpz_poly, nmod_poly
from first_I_qplus_gdim275_reciprocal_source import exact_forms
from verify_first_I_qplus_gdim269_diagonal_empty import archive, BASE, PINS, ROOT, CTX, N, R, L, polygon
from verify_first_I_qplus_gdim274_square_empty import projection, slopes, root_difference_bound


def shifted_order(forms, at_zero, weight, center):
    polygons = []
    for pair in forms:
        d,e,_ = pair[0].degrees()
        support = set()
        for q in pair:
            terms = {(int(d-i) if at_zero else int(i),int(j) if at_zero else int(e-j)):c
                     for (i,j,_),c in q.to_dict().items()}
            base = min(j+weight*i for i,j in terms)
            lifted = CTX.from_dict({(i,j+weight*i-base,0):c for (i,j),c in terms.items()})
            support.update(lifted.compose(N+center,R,L).to_dict())
        polygons.append(polygon(support))
    return root_difference_bound(polygons,positive_only=True)


def quadratic_center(pair):
    # r=0, x=1/n=r²(3+k+y).  Four positive-order roots in each form.
    d = int(pair[0].degrees()[0])
    components = [{(d-int(i),int(j)):int(c) for (i,j,_),c in q.to_dict().items()} for q in pair]
    keys = components[0].keys() | components[1].keys()
    base = min(j+2*i for i,j in keys)
    powers = [(1,0)]
    for _ in range(d):
        a,b = powers[-1]
        powers.append((3*a+b,a+b))
    terms = {}
    for i,j in keys:
        h = j+2*i-base
        if h>4:
            continue
        a,b = (v.get((i,j),0) for v in components)
        for v in range(min(i,4-h)+1):
            x,y = powers[i-v]
            c,t = terms.get((v,h),(0,0))
            w = math.comb(i,v)
            terms[v,h] = c+w*(a*x+b*y),t+w*(a*y+b*x-2*b*y)
    assert all(not a and not b for (v,h),(a,b) in terms.items() if v+h<4)
    assert terms.get((4,0),(0,0)) != (0,0)


def cyclotomic_jet(q, order, center, weight, base, m, ramification):
    # W=t^(-base) q(t^weight*(center+y),zeta+t), in Z[zeta,y,t].
    defining = fmpz_poly([1,1,1] if order==3 else [1,-1,1,-1,1])
    c = fmpz_poly(center)
    powers = [fmpz_poly([1])]
    for _ in range(int(q.degrees()[0])):
        powers.append(powers[-1]*c%defining)
    groups = defaultdict(lambda:[0]*order)
    for (i,j,_),coeff in q.to_dict().items():
        i,j = int(i),int(j)
        last = base+m//ramification-weight*i
        for h in range(min(j,last)+1):
            groups[i,h][(j-h)%order] += int(coeff)*math.comb(j,h)
    terms = {}
    for (i,h),block in groups.items():
        coeff = fmpz_poly(block)%defining
        level = h+weight*i-base
        if level<0:
            assert not coeff
            continue
        for v in range(min(i,m-ramification*level)+1):
            value = coeff*powers[i-v]*math.comb(i,v)
            terms[v,level] = (terms.get((v,level),fmpz_poly([]))+value)%defining
    assert all(not c for (v,h),c in terms.items() if v+ramification*h<m)
    return bool(terms.get((m,0),fmpz_poly([])))


def field_coefficients(pair, p, k, variable, fixed):
    a,b = pair
    q = a+k*b
    if fixed:
        q = q.subs(fixed)
    terms = q.to_dict()
    assert all(all(j==variable or ex[j]==0 for j in range(3)) for ex in terms)
    values = {m[variable]:int(c)%p for m,c in terms.items()}
    return nmod_poly([values.get(i,0) for i in range(q.degrees()[variable]+1)],p)


def order_ten_branch(projected, native):
    p,k,zeta = 65521,361,44512
    assert (k*k+2*k-1)%p==0 and pow(zeta,5,p)==p-1 and zeta!=p-1
    s = pow(zeta,-1,p)
    b = (1+zeta*zeta+pow(zeta,-2,p))%p
    beta = -(s-zeta)*(s-zeta*zeta)%p
    assert b==59513 and beta==44513
    x = nmod_poly([0,1],p)
    univariates = [field_coefficients(pair,p,k,0,{'r':zeta}) for pair in projected]
    assert [q.degree() for q in univariates]==[56,88]
    assert univariates[0].gcd(univariates[1])==(x-b)**2
    residual = []
    for pair in native[:2]:
        q = field_coefficients(pair,p,k,2,{'r':zeta,'n':b})
        g,rem = divmod(q,(x-beta)**2)
        assert not rem and g.degree()==6
        residual.append(g)
    assert residual[0].gcd(residual[1]).degree()==0


def interpolation(values, p):
    # Equally spaced nodes 2,...,D+2 and a balanced Lagrange product tree.
    d = len(values)-1
    factorials = [1]
    for i in range(1,d+1):
        factorials.append(factorials[-1]*i%p)
    tree = []
    for i,y in enumerate(values):
        derivative = factorials[i]*factorials[d-i]*(-1 if (d-i)%2 else 1)
        tree.append((nmod_poly([-i-2,1],p),nmod_poly([y*pow(derivative,-1,p)%p],p)))
    while len(tree)>1:
        updated = []
        for i in range(0,len(tree)-1,2):
            a,b = tree[i]
            c,e = tree[i+1]
            updated.append((a*c,b*c+e*a))
        if len(tree)%2:
            updated.append(tree[-1])
        tree = updated
    return tree[0][1]


def reciprocal_test(forms):
    p,k,d = 65537,4079,34587
    coeffs = []
    for a,b in forms:
        q = a+k*b
        terms = q.to_dict()
        u,v,_ = q.degrees()
        coeffs.append([nmod_poly([int(terms.get((i,j,0),0))%p for j in range(v+1)],p) for i in range(u+1)])
    assert [len(c)-1 for c in coeffs]==[56,88]
    values = []
    for t in range(2,d+3):
        f,g = [nmod_poly([int(q(t)) for q in row],p) for row in coeffs]
        u,v = f.degree(),g.degree()
        h = 0
        if f and g and (u==56 or v==88):
            # Padding the first slot contributes (-1)^88 per infinity root.
            h = int(f.resultant(g))*pow(int(f.leading_coefficient()),88-v,p)*pow(int(g.leading_coefficient()),56-u,p)%p
        divisor = pow(t,5851,p)*pow(t-1,4321,p)*pow(t+1,109,p)
        divisor *= pow(t*t+t+1,162,p)*pow(t**4-t**3+t*t-t+1,4,p)
        values.append(h*pow(divisor,-1,p)%p)
    q = interpolation(values,p)
    assert q.degree()==d and q[0] and q.leading_coefficient()
    assert q.gcd(q.reverse(degree=d)).degree()==0


def main():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    start = now = time.monotonic()
    label = 'source decoding'
    def phase(next_label):
        nonlocal now,label
        end = time.monotonic()
        print(f'{label}: {end-now:.3f}s',flush=True)
        remaining = math.floor(start+600-end)
        assert remaining>0
        signal.alarm(min(120,remaining))
        now,label = end,next_label
    signal.alarm(120)
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()==PINS[BASE]
    packet = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    native = exact_forms(packet['actual_original_physical_closed_Q'],phase)
    forms = []
    B = N*R**2-R**4-R**2-1
    for i,bits,known in ((1,927,(4,45,0,7,0)),(2,1175,(4,41,0,6,0))):
        pair = projection(native[0],native[i],bits,known,phase)
        divided = []
        for q in pair:
            value,rem = divmod(q,B**4)
            assert not rem
            divided.append(value)
        forms.append(divided)
    assert [v[0].degrees() for v in forms] == [(56,302,0),(88,417,0)]
    for pt,shift,expected in ((0,0,5684),(1,3,4321),(-1,-1,109),(None,0,4558)):
        phase(f'base polygon {pt}')
        assert root_difference_bound(slopes(forms,pt,shift))==expected
    for at_zero,w,expected in ((True,2,151),(False,-1,12),(False,-2,150)):
        phase(f'angular polygon of weight {w}')
        assert shifted_order(forms,at_zero,w,1)==expected
    phase('quadratic and cyclotomic jets')
    for pair in forms:
        quadratic_center(pair)
        for params in ((3,[0],0,0,12,1),(3,[-2,2],1,12,6,2),(10,[1,0,1,-1],0,0,2,1)):
            leading = [cyclotomic_jet(q,*params) for q in pair]
            assert any(leading)
    phase('primitive tenth-root fiber')
    order_ten_branch(forms,native)
    assert 302*88+417*56-(4558+12+150)-(5684+151+16)-4321-109-2*(144+18)-4*4==34587
    phase('finite-field scalar interpolation and reciprocal gcd')
    reciprocal_test(forms)
    phase('complete')
    print('PASS general qplus reciprocal locus AS empty, primitive third/tenth roots covered, degree 34587 and reciprocal gcd zero')


if __name__ == '__main__':
    main()
