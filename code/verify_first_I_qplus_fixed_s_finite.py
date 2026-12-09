#!/usr/bin/env python3
"""Rule out every constant-s curve using a polynomial restriction to r=-1."""
import hashlib
import math
import resource
import signal
import time

from flint import nmod_poly
from first_I_qplus_fixed_s_source import exact_forms
from verify_first_I_qplus_gdim269_diagonal_empty import archive, BASE, PINS, ROOT, CTX, N, R as S, L, polygon
from verify_first_I_qplus_gdim274_square_empty import projection, angular_multiplicity, root_difference_bound
from verify_first_I_qplus_gdim275_reciprocal_empty import interpolation


def local_charts(forms,point,steps):
    polygons = []
    for pair in forms:
        degree = max(int(q.degrees()[1]) for q in pair)
        if point is None:
            local = [CTX.from_dict({(i,degree-j,e):v for (i,j,e),v in q.to_dict().items()})
                     for q in pair]
        elif point:
            local = [q.compose(N,S+point,L) for q in pair]
        else:
            local = pair
        for weight,center in steps:
            origin = min(int(j+weight*i) for q in local for i,j,_ in q.to_dict())
            local = [CTX.from_dict({(i,j+weight*i-origin,0):v for (i,j,_),v in q.to_dict().items()})
                     .compose(N+center,S,L) for q in local]
        support = set().union(*(q.to_dict() for q in local))
        polygons.append(polygon(support))
    return polygons


def boundary_orders(forms,phase):
    # Every positive-only contribution is a refinement of one specific root cluster.
    checks = [(0,[],False,2022),(0,[(-1,-1)],True,132),(0,[(-1,-1),(1,1)],True,18),
              (1,[(0,-1)],False,3936),(1,[(0,3)],True,22),(-1,[(0,-1)],False,109),
              (None,[],False,2747),(None,[(-1,-1)],True,133),(None,[(-1,-1),(1,1)],True,18)]
    for point,steps,positive,expected in checks:
        phase(f'Newton polygons at {point} with shifts {steps}')
        assert root_difference_bound(local_charts(forms,point,steps),positive)==expected
    phase('second angular direction at infinity')
    for pair in forms:
        angular_multiplicity(pair,(-1,1),4)
    assert (2022+132+18,3936+22,2747+133+18+4**2)==(2172,3958,2914)


def reciprocal_check(forms):
    p,k,degree = 65537,4079,21463
    assert (k*k+2*k-1)%p == 0
    assert 185*88+256*56-2172-3958-109-2914==degree
    coefficients = []
    for a,b in forms:
        q = a+k*b
        grid = q.to_dict()
        d,e,_ = q.degrees()
        coefficients.append([nmod_poly([int(grid.get((i,j,0),0))%p for j in range(e+1)],p)
                             for i in range(d+1)])
    assert [len(row)-1 for row in coefficients] == [56,88]
    values = []
    for s in range(2,degree+3):
        f,g = [nmod_poly([int(q(s)) for q in row],p) for row in coefficients]
        u,v = f.degree(),g.degree()
        result = 0
        if f and g and (u==56 or v==88):
            result = int(f.resultant(g))*pow(int(f.leading_coefficient()),88-v,p)
            result *= pow(int(g.leading_coefficient()),56-u,p)
        divisor = pow(s,2172,p)*pow(s-1,3958,p)*pow(s+1,109,p)
        values.append(result*pow(divisor,-1,p)%p)
    h = interpolation(values,p)
    assert h.degree()==degree and h[0] and h.gcd(h.reverse(degree=degree)).degree()==0


def main():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    start = previous = time.monotonic()
    label = 'original parent coefficients'
    def phase(next_label):
        nonlocal previous,label
        current = time.monotonic()
        print(f'{label}: {current-previous:.3f}s',flush=True)
        remaining = math.floor(start+600-current)
        assert remaining>0
        signal.alarm(min(remaining,120))
        previous,label = current,next_label
    signal.alarm(120)
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()==PINS[BASE]
    packet = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    native = exact_forms(packet['actual_original_physical_closed_Q'],phase)
    factors = ((14,6,7),(6,9,6))
    projections = []
    for i,bits,scales in zip((1,2),(847,1069),factors,strict=True):
        pair = projection(native[0],native[i],bits,(0,*scales,0),phase)
        divided = []
        for q in pair:
            value,rem = divmod(q,((N+1)*((N-1)*S+S**2+1))**4)
            assert not rem
            divided.append(value)
        projections.append(divided)
    assert [q.degrees() for pair in projections for q in pair] == [(56,185,0)]*2+[(88,256,0)]*2
    boundary_orders(projections,phase)
    phase('reciprocal test at 21464 interpolation points')
    reciprocal_check(projections)
    phase('finished')
    print('PASS every fixed s has finitely many general qplus candidates; reciprocal degree 21463')


if __name__=='__main__':
    main()
