"""Verify the mixed Newton volume of the original and reflected four-parent equations."""
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
import json
import resource
import signal

from flint import fmpz_mat
from verify_first_I_ex271_parent_minors import DATA, PIN, ROOT

CERT = 'certificates/first_I_qplus_parent_newton_volumes.json'


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def facets_and_volume(vertices,normals):
    # A proposed facet is certified by its exact support value and affine rank.
    # Recursively check that every ridge belongs to two proposed facets.
    dimension = len(vertices[0])
    indices = frozenset(range(len(vertices)))

    @lru_cache(None)
    def rank(face):
        if not face:
            return -1
        v = vertices[min(face)]
        return fmpz_mat([[x-y for x,y in zip(vertices[i],v,strict=True)] for i in face]).rank()

    def top_face(normal):
        heights = [dot(normal,v) for v in vertices]
        h = max(heights)
        return frozenset(i for i,val in enumerate(heights) if val==h),h

    supports = [top_face(normal) for normal in normals]
    boundary = {face for face,h in supports}
    assert rank(indices)==dimension and all(rank(f)==dimension-1 for f in boundary)

    @lru_cache(None)
    def facets(face):
        dim = rank(face)
        if dim==0:
            assert len(face)==1
            return ()
        if dim==1:
            # Every supplied vertex in a one-dimensional face must be an endpoint.
            assert len(face)==2
            return tuple(frozenset([i]) for i in sorted(face))
        intersections = {face&other for other in boundary}
        candidates = [f for f in intersections if f and rank(f)==dim-1]
        assert len(candidates)>=dim+1
        counts = Counter(ridge for f in candidates for ridge in facets(f))
        assert counts and set(counts.values())=={2}
        return candidates

    @lru_cache(None)
    def triangulation(face):
        if len(face)==1:
            return [tuple(face)]
        apex = min(face)
        return [(apex,*simplex) for f in facets(face) if apex not in f for simplex in triangulation(f)]

    volume = 0
    for simplex in triangulation(indices):
        assert len(simplex)==dimension+1
        base = vertices[simplex[0]]
        delta = fmpz_mat([[x-y for x,y in zip(vertices[i],base,strict=True)] for i in simplex[1:]])
        det = abs(int(delta.det()))
        assert det
        volume += det
    return volume,[h for face,h in supports]


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    src = (ROOT/DATA).read_bytes()
    assert hashlib.sha256(src).hexdigest()==PIN
    forms = json.loads(gzip.decompress(src))
    original,full = set(),set()
    for j,form in enumerate(forms):
        exponents = {tuple(term[:4]) for term in form}
        smax = max(s for n,s,r,l in exponents)
        rmax = max(r+l for n,s,r,l in exponents)
        reflected = {(n,smax-s,rmax-r-l,l) for n,s,r,l in exponents}
        if j<2:
            original.update(exponents|reflected)
        full.update(exponents|reflected)
    packet = json.loads((ROOT/CERT).read_text())
    polygons = []
    volumes = []
    for key,exponents in [('small',original),('full',full)]:
        vertices = [tuple(v) for v in packet[key+'_vertices']]
        normals = packet[key+'_normals']
        assert set(vertices)<=exponents
        volume,heights = facets_and_volume(vertices,normals)
        assert all(max(dot(normal,v) for v in exponents)==h for normal,h in zip(normals,heights,strict=True))
        polygons.append(vertices)
        volumes.append(volume)
    P,Q = polygons
    for a,b in [(1,1),(2,1),(1,2)]:
        vertices = [tuple(a*x+b*y for x,y in zip(P[i],Q[j],strict=True)) for i,j in packet['sum_indices']]
        normals = packet['sum_normals']
        volume,heights = facets_and_volume(vertices,normals)
        assert all(a*max(dot(normal,v) for v in P)+b*max(dot(normal,v) for v in Q)==h
                   for normal,h in zip(normals,heights,strict=True))
        volumes.append(volume)
    assert volumes==[58078,222426,1949856,7855250,12217598]
    p,q,both,ppq,pqq = volumes
    assert 7*(p+q)+10*both-ppq-pqq==12*115770
    print('PASS exact mixed volume 115770; all supporting facets and integral triangulations certified')


if __name__=='__main__':
    verify()
