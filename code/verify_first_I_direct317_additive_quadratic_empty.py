"""Exclude k^2-2k-1=0 on the finite transverse additive first-form chart."""
from itertools import combinations
from pathlib import Path
import gzip
import hashlib
import json

from flint import fmpq

from first_I_ex313_additive_parent_table import H, S, SO, SZ, d, det3, k, primitive, s, table

FIELD = k*k-2*k-1
BASE = (s,H,d,s-1,H-1,H-s)
CERT = Path(__file__).resolve().parents[1]/'certificates/first_I_direct317_additive_quadratic_empty.json.gz'


def monic(poly):
    # Normalize the leading coefficient over Q(k), with the variable order s,H,d.
    exps = poly.to_dict()
    i,h,l = max((i,h,l) for i,h,_,l in exps)
    a = exps.get((i,h,0,l),0)
    b = exps.get((i,h,1,l),0)
    return ((poly*(a+2*b-b*k))%FIELD)/(a*a+2*a*b-b*b)


def certificate(tape, polys, gates):
    vals = []
    for op,parents,n,coeffs in tape:
        assert all(0 <= i < len(vals) for i in parents)
        if op=='input':
            f = polys[n]
        elif op=='div':
            f,rem = divmod(vals[parents[0]],gates[n])
            assert not rem
        else:
            assert op=='lin' and len(parents)==len(coeffs)
            f = sum((vals[i]*(fmpq(a)+fmpq(b)*k)
                     for i,(a,b) in zip(parents,coeffs)),SZ)%FIELD
        vals.append(monic(f))
    assert vals[-1]==SO


def at_inverse(row,den):
    top = max(q.degrees()[3] for q in row if q)
    return [sum((v*s**a*H**b*k**e*den**(top-i) for (a,b,e,i),v in f.to_dict().items()),SZ)
            for f in row]


def check():
    compressed = CERT.read_bytes()
    assert hashlib.sha256(compressed).hexdigest()=='d64dc47990b69e48734527e749edc8aeb35220f9780a8c6d705a2a0f046ca9bd'
    tapes = json.loads(gzip.decompress(compressed))
    assert [len(t) for t in tapes]==[139,19,16]
    M = [[q%FIELD for q in row] for row in table()]
    opened = BASE+(s*d-1,H*d-1)
    q3 = [primitive(det3(rows)%FIELD,opened) for rows in combinations(M,3)]
    certificate(tapes[0],q3,opened)
    closed = (s,H,s-1,H-1,H-s)
    for den,first,second,tape in [(s,2,1,tapes[1]),(H,1,2,tapes[2])]:
        N = [at_inverse(row,den) for row in M]
        minors=[]
        for a,b in combinations(N,2):
            assert (a[0]*b[first]-a[first]*b[0])%FIELD==0
            minors.append(primitive((a[0]*b[second]-a[second]*b[0])%FIELD,closed))
        certificate(tape,minors,closed)
    print('PASS additive transverse ordinary branch k^2-2k-1=0 excluded in both embeddings at all s,H,d')


if __name__=='__main__':
    check()
