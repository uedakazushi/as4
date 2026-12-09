#!/usr/bin/env python3
"""Integer convex hull for the five necessary minors of the genuine parent."""
import gzip
import hashlib
import json
from itertools import combinations
from math import gcd

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_diagonal_structural_jets import SOURCE, SHA256

VERTICES = [(0,0,18),(0,0,20),(0,1,16),(0,7,20),(0,11,1),
            (0,12,0),(0,19,0),(0,19,2),(5,6,11),(6,6,12),
            (6,6,14),(6,7,14),(6,12,6),(6,13,6),(6,13,8)]
SHIFTS = [(0,1,1),(0,1,1),(0,0,1),(0,1,2),(0,0,0)]


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def cross(x,y):
    a,b,c = x
    d,e,f = y
    return (b*f-c*e,c*d-a*f,a*e-b*d)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def supporting_planes():
    planes = set()
    for a,b,c in combinations(VERTICES,3):
        normal = cross(sub(b,a),sub(c,a))
        factor = gcd(*normal)
        if not factor:
            continue
        normal = tuple(x//factor for x in normal)
        sides = [dot(normal,sub(x,a)) for x in VERTICES]
        if min(sides) < 0 < max(sides):
            continue
        if min(sides) == 0:
            normal = tuple(-x for x in normal)
        planes.add((normal,dot(normal,a)))
    return sorted(planes)


def ordered_corners(points, normal):
    # Project onto a coordinate plane transversely, then monotone-chain hull.
    drop = next(i for i,x in enumerate(normal) if x)
    def project(x):
        return tuple(a for i,a in enumerate(x) if i != drop)
    points = sorted(points,key=project)
    def chain(seq):
        ans = []
        for x in seq:
            while len(ans) >= 2:
                a,b = map(project,ans[-2:])
                c = project(x)
                if (b[0]-a[0])*(c[1]-a[1]) > (b[1]-a[1])*(c[0]-a[0]):
                    break
                ans.pop()
            ans.append(x)
        return ans
    return chain(points)[:-1] + chain(reversed(points))[:-1]


def main():
    raw = SOURCE.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SHA256
    rows = json.loads(gzip.decompress(raw))['fresh_literal_five_QQ_leading_unit_and_whole_uniform_parent_n_monic_relation']['actual_five_parent_scalar_sources']
    ctx = fmpq_mpoly_ctx.get(('n','s','r','ell','k'))
    support = set()
    for row, shift in zip(rows,SHIFTS,strict=True):
        for i,s,r,ell,k in fmpq_mpoly(row,ctx).to_dict():
            assert not ell and k <= 1
            support.add(tuple(int(a+b) for a,b in zip((i,s,r),shift)))
    assert len(support) == 713 and set(VERTICES) <= support
    assert {(5,12,6),(6,12,6),(5,13,6),(5,12,7)} <= support
    planes = supporting_planes()
    apex = VERTICES[0]
    volume = 0
    triangles = 0
    for normal,h in planes:
        assert all(dot(normal,x) <= h for x in support)
        face = [x for x in VERTICES if dot(normal,x) == h]
        corners = ordered_corners(face,normal)
        for j in range(1,len(corners)-1):
            a,b,c = [sub(x,apex) for x in (corners[0],corners[j],corners[j+1])]
            volume += abs(dot(a,cross(b,c)))
            triangles += 1
    assert triangles == 26 and volume == 3187
    print(f'PASS {len(support)} supports, {len(planes)} facets, {triangles} triangles, normalized volume {volume}')


if __name__ == '__main__':
    main()
