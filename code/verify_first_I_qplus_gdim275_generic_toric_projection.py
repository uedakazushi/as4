#!/usr/bin/env python3
"""Bound nested resultants at r=0 and infinity over the exact generic field K(s)."""
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from flint import fmpz_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
CERT = 'certificates/first_I_ex271_parent_minors.json.gz'
SHA = '002b85072523c46f8efc2cc21e1fc29d200f45b039d6c83bc97e6d27804f32b6'


def lower_hull(points):
    hull = []
    for i,y in points:
        while len(hull)>1:
            a,b = hull[-2]
            c,d = hull[-1]
            if (y-d)*(c-a)>(d-b)*(i-c):
                break
            hull.pop()
        hull.append((i,y))
    return hull


def resultant_bound(first, second):
    hull = lower_hull(first)
    value = second[-1][0]*hull[-1][1]
    for (i,v),(j,w) in zip(hull,hull[1:]):
        root_weight = Fraction(v-w,j-i)
        value += (j-i)*min(a+t*root_weight for t,a in second)
    return value


def projection(supports, direction, weights, expected, expected_hulls, bound):
    samples = []
    for n_weight in weights:
        ell_profiles = []
        for rows in supports:
            ell_profiles.append([(j,min(n_weight*i+direction*r for i,r,l in rows if l==j))
                                 for j in range(max(l for i,r,l in rows)+1)])
        inner = [resultant_bound(ell_profiles[0],profile) for profile in ell_profiles[1:]]
        monic_gate = min(direction+n_weight,2*direction,direction,0)
        divisor = 8*monic_gate+25*direction+8*min(direction,0)
        samples.append([v-divisor for v in inner])
        if direction==1 and n_weight==0:
            assert inner==[25,25] and monic_gate==0
    assert samples==expected
    profiles = [[(j,max(math.ceil(vals[k]-w*j) for w,vals in zip(weights,samples))) for j in range(d+1)]
                for k,d in enumerate((56,88))]
    assert [lower_hull(q) for q in profiles]==expected_hulls
    assert resultant_bound(*profiles)==bound


def verify_double_points(rows):
    ctx = fmpz_mpoly_ctx.get(('n','s'))
    n,_ = ctx.gens()
    for dr,dl in ((0,0),(1,0),(0,1)):
        for c in (4,5):
            by_ell, diagonal = {},{}
            for record in rows:
                i,s,r,l = record[:4]
                if r<dr or l<dl:
                    continue
                weight = math.comb(r,dr)*math.comb(l,dl)*record[c]
                terms = by_ell.setdefault(l-dl,{})
                terms[i,s] = terms.get((i,s),0)+weight
                if l==dl:
                    key = i,s+r-dr
                    diagonal[key] = diagonal.get(key,0)+weight
            at_one = sum((ctx.from_dict(d)*(3-n)**l for l,d in by_ell.items()),ctx.constant(0))
            assert not at_one and not ctx.from_dict(diagonal)


def main():
    data = (ROOT/CERT).read_bytes()
    assert hashlib.sha256(data).hexdigest()==SHA
    supports = []
    for form in json.loads(gzip.decompress(data)):
        assert all((a or b) for n,s,r,l,a,b in form)
        assert len({(n,s,r,l) for n,s,r,l,a,b in form})==len(form)
        verify_double_points(form)
        supports.append({(n,r,l) for n,s,r,l,a,b in form})
    assert [max(i+j for i,r,j in f) for f in supports]==[8,8,12]
    assert [max(j for i,r,j in f) for f in supports]==[8,8,11]
    projection(supports,1,[-2,-1,0,1],
               [[-64,-112],[-9,-26],[0,0],[0,5]],
               [[(0,0),(9,0),(55,46),(56,48)],[(0,5),(5,0),(26,0),(86,60),(88,64)]],2916)
    projection(supports,-1,[-2,Fraction(-3,2),-1,0],
               [[-214,-316],[-186,-272],[-158,-229],[-143,-202]],
               [[(0,-143),(15,-143),(56,-102)],[(0,-202),(27,-202),(86,-143),(88,-140)]],-21395)
    print('PASS exact K(s) supports, inner r^25 (r-1)^4 (r-s)^4, outer r-order >=2916 and r-degree <=21395')


if __name__=='__main__':
    main()
