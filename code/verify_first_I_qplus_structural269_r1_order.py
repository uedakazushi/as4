#!/usr/bin/env python3
"""Characteristic-zero weighted jets at the r=1 boundary of the parent eliminant."""
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
import math

from flint import fmpz_mpoly_ctx

from first_I_reflected_regular_points import archive


CERT = 'certificates/first_I_ex271_parent_minors.json.gz'
SHA = '0f33d218e29517f68c92f6118eb789c095e4d7ae1b48127445c5e4f47f33c687'
CTX = fmpz_mpoly_ctx.get(('s','x','y','w'))
S,X,Y,W = CTX.gens()
R = 1+X
SR = S*R
N = SR+S**2+R**2+SR*Y
ELL = -(S-R)*(S-R**2)+SR*(W-Y)
CUT = X**7


def weighted_orders(encoded):
    pairs = [[(v[:4],v[i]) for v in encoded if v[i]] for i in (4,5)]
    support = set()
    for component in pairs:
        coefficients = defaultdict(dict)
        degree = 0
        for (n,s,r,ell),c in component:
            coefficients[n,ell][s,r,0,0] = c
            degree = max(degree,n+ell)
        powers = []
        for p in (N,ELL,SR):
            row = [CTX.constant(1)]
            for j in range(degree):
                row.append(row[-1]*p % CUT)
            powers.append(row)
        total = CTX.constant(0)
        for (i,j),terms in coefficients.items():
            coefficient = CTX.from_dict(terms).compose(S,R,Y,W) % CUT
            weight = powers[0][i]*powers[1][j] % CUT
            weight = weight*powers[2][degree-i-j] % CUT
            total += coefficient*weight % CUT
        support.update(total.to_dict())
    weights = ((1,1,1),(1,1,2),(2,3,4))
    return [min(sum(int(v)*c for v,c in zip(m[1:],wt)) for m in support) for wt in weights]


def slopes(costs):
    hull = []
    for i,c in enumerate(costs):
        while len(hull)>1:
            a,b = hull[-2]
            u,v = hull[-1]
            if (c-v)*(u-a) > (v-b)*(i-u):
                break
            hull.pop()
        hull.append((i,c))
    return [(Fraction(a-b,v-u),v-u) for (u,a),(v,b) in zip(hull,hull[1:]) if a>b]


def bound(costs0,costs1):
    a,b = slopes(costs0),slopes(costs1)
    return sum(min(u,v)*i*j for u,i in a for v,j in b)


def check(packet):
    digest = hashlib.sha256(json.dumps(packet,separators=(',',':')).encode()).hexdigest()
    assert digest == SHA
    for raw in packet:
        assert weighted_orders(raw) == [4,6,14]
    for d in (8,11):
        for threshold,profile in ((20,[6,4,2,1]),(50,[14,10,6,2])):
            assert bound(profile+[0]*(9-len(profile)),profile+[0]*(d+1-len(profile))) == threshold
    # Ordinary order >=12 and (2,3)-order >=30 in (x,y) after the two local divisions.
    costs = [max(12-j, math.ceil(Fraction(30-3*j,2)),0) for j in range(97)]
    assert slopes(costs[:57]) == [(Fraction(3,2),6),(1,6)]
    assert bound(costs[:57],costs) == 162
    print('PASS all three true r=1 weighted jets and the outer resultant valuation 162')


if __name__ == '__main__':
    check(archive(CERT))
