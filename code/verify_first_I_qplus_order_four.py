#!/usr/bin/env python3
"""Exclude s of order four using the additional parent contact at r=1."""
import hashlib
import json
import math
import resource
import signal
from collections import defaultdict
from fractions import Fraction

from flint import fmpz_mpoly_ctx, nmod_poly
from first_I_reflected_regular_points import archive
from verify_first_I_qplus_projection_diagonal_contact import min_resultant
from verify_first_I_qplus_structural269_r1_order import CERT, SHA
from verify_first_I_qplus_two_power_torsion import P, RESIDUAL_BOUND, X, coefficients, project, section

CTX = fmpz_mpoly_ctx.get(('s','x','y','w'))
S,X0,Y,W = CTX.gens()
R = 1+X0
SR = S*R
GATE = S**2+1
CUT = X0**11
WEIGHTS = ((1,1),(2,3),(2,5))


def reduce_jet(poly):
    return poly%GATE%CUT


def source_profiles(row):
    degree = max(a+e for a,_,_,e,_,_ in row)
    numerator_n = SR+S*S+R*R+SR*Y
    numerator_l = -(S-R)*(S-R*R)+SR*(W-Y)
    powers = []
    for value in (numerator_n,numerator_l,SR):
        pp = [CTX.constant(1)]
        for _ in range(degree):
            pp.append(reduce_jet(pp[-1]*value))
        powers.append(pp)
    terms = set()
    for component in (4,5):
        grouped = defaultdict(lambda:defaultdict(int))
        for mon in row:
            n,s,r,ell = mon[:4]
            grouped[n,ell][s%2,r,0,0] += (-1)**(s//2)*mon[component]
        total = CTX.constant(0)
        for (n,ell),cs in grouped.items():
            coeff = CTX.from_dict(cs).compose(S,R,Y,W)
            value = reduce_jet(coeff*powers[0][n])*reduce_jet(powers[1][ell]*powers[2][degree-n-ell])
            total += reduce_jet(value)
        terms.update(tuple(map(int,m)) for m in reduce_jet(total).to_dict())
    w_degree = max(m[3] for m in terms)
    profiles=[]
    for u,v in WEIGHTS:
        costs = [min(u*x+v*y for _,x,y,w in terms if w==j) for j in range(w_degree+1)]
        assert max(costs)<u*11
        profiles.append(list(enumerate(costs)))
    return profiles


def additional_contact(packet):
    prof = [source_profiles(row) for row in packet]
    quotient_bounds = []
    for j,(u,v) in enumerate(WEIGHTS):
        raw = [min_resultant(prof[0][j],p[j]) for p in prof[1:]]
        assert raw[0]==raw[1]
        quotient_bounds.append(raw[0]-4*u-4*v)
    assert quotient_bounds==[12,30,34]
    def lower_polygon(d):
        return [(j,max(0,*(math.ceil(Fraction(h-v*j,u))
                            for (u,v),h in zip(WEIGHTS,quotient_bounds)))) for j in range(d+1)]
    assert min_resultant(lower_polygon(56),lower_polygon(88))==166
    print('PASS s²+1 and r=1: inner weighted orders 12,30,34; outer order at least 166',flush=True)


def order_four_residue(packet):
    s,k = 686408,156435
    assert P==786433 and (s*s+1)%P==0 and (k*k+2*k-1)%P==0
    residuals=[]
    for a in (s,pow(s,-1,P)):
        h,rem = divmod(project(packet,a,k),(X-1)**4)
        assert not rem and h[0]
        residuals.append(h)
    degree = RESIDUAL_BOUND-4
    reverse = residuals[1].reverse(degree=degree)
    assert reverse.degree()==degree
    common = residuals[0].gcd(reverse)
    assert common==(X*X+X+1)**4
    rows = coefficients(section(packet,s,k,swapped=True))
    for g,_ in common.factor()[1]:
        assert g.degree()==1
        r = (-int(g[0])*pow(int(g[1]),-1,P))%P
        assert r*(r-1)*(r-s)*(r*r-s)%P
        a,b = (nmod_poly([int(f(r)) for f in cs],P) for cs in rows)
        assert (a.degree(),b.degree(),a.gcd(b).degree())==(56,88,0)
    print('PASS primitive fourth-root s: reciprocal residual gcd Φ3^4; both roots excluded',flush=True)


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    packet = archive(CERT)
    assert hashlib.sha256(json.dumps(packet,separators=(',',':')).encode()).hexdigest()==SHA
    additional_contact(packet)
    order_four_residue(packet)
    signal.alarm(0)


if __name__=='__main__':
    verify()
