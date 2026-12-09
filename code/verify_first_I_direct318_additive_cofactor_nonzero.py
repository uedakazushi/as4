"""Exclude the closed first cofactor of the ordinary transverse additive parent table."""
from functools import reduce
from itertools import combinations
from pathlib import Path
import gzip
import hashlib
import json

from flint import fmpq, fmpq_mpoly_ctx

import first_I_ex313_additive_parent_table as source
from first_I_ex313_additive_parent_table import det3, primitive, table

T = fmpq_mpoly_ctx.get(('l','k','z'))
l,k,z = T.gens()
zero,one = T.constant(0),T.constant(1)
C = k*(k-2)
units = (l,l-1,l+C,l*l+C,k,k-1,k+1,k-2,k-3,z,k*k-2*k-1)
F = (k-2)*(k+1)*z+k-3
G = l*(C+1)*(1-C*z*z)+(2*C*(l*l-C)+l*(C-1)**2)*z
certfile = Path(__file__).resolve().parents[1]/'certificates/first_I_direct318_additive_cofactor_nonzero.json.gz'


def prim(f):
    return primitive(f,units)


def strip_row(row):
    # Cancel only factors belonging to the proved unit list.
    g = reduce(lambda a,b:a.gcd(b),row)
    removed = g/prim(g)
    return [q/removed for q in row]


def normalized_matrix():
    sn,sd = -l*(l-1),l+C
    hn,hd = C*(l-1),l*(l+C)
    assert sn*C*(hn-hd)**2*sd+hn*hd*(sn-sd)**2==0
    assert (sn-sd)*hd==l*sd*(hn-hd)
    native=table()
    a,b=native[:2]
    S,H,K=source.s,source.H,source.k
    gate=S*K*(K-2)*(H-1)**2+H*(S-1)**2
    assert primitive(a[1]*b[2]-a[2]*b[1],source.SUNITS+(H-S,))==gate
    out=[]
    for row in native:
        a = max(f.degrees()[0] for f in row if f)
        b = max(f.degrees()[1] for f in row if f)
        body = [sum((val*sn**i*sd**(a-i)*hn**h*hd**(b-h)*k**j*z**e
                     for (i,h,j,e),val in f.to_dict().items()),zero) for f in row]
        body = strip_row(body)
        n = max(f.degrees()[2] for f in body if f)
        out.append(strip_row([sum((val*l**i*k**j*z**e*(l+C)**e*(l-1)**(n-e)
                                   for (i,j,e),val in f.to_dict().items()),zero) for f in body]))
    a,b = out[:2]
    assert not a[1]*b[2]-a[2]*b[1]
    assert 2*prim(a[2]*b[0]-a[0]*b[2])==(l+k)*F*G
    assert 2*prim(a[0]*b[1]-a[1]*b[0])==(l-k+2)*F*G
    return out


def zcoeff(f,n):
    return sum((v*l**i*k**h for (i,h,j),v in f.to_dict().items() if j==n),zero)


def reduce_on(f,branch):
    degree = branch.degrees()[2]
    lead = zcoeff(branch,degree)
    assert prim(lead)==one
    while f and f.degrees()[2]>=degree:
        n = f.degrees()[2]
        f = prim(lead*f-z**(n-degree)*zcoeff(f,n)*branch)
    return f


def replay(tape,inputs):
    vals=[]
    for op,parents,idx,ww in tape:
        assert all(0<=p<len(vals) for p in parents)
        if op=='input':
            f=inputs[idx]
        elif op=='mul':
            f=vals[parents[0]]*T.gens()[idx]
        elif op=='div':
            f,r=divmod(vals[parents[0]],units[idx])
            assert not r
        else:
            assert op=='lin' and len(parents)==len(ww)
            f=sum((fmpq(w)*vals[p] for w,p in zip(ww,parents)),zero)
        vals.append(f/f.leading_coefficient())
    assert vals[-1]==one


def check():
    compressed=certfile.read_bytes()
    assert hashlib.sha256(compressed).hexdigest()=='e6bea8aa245027f502a5b0da78f84b1c0a763508f845c6d82ccd2ae5eb18112c'
    tapes=json.loads(gzip.decompress(compressed))
    assert [len(tape) for tape in tapes]==[455,604]
    mat=normalized_matrix()
    minors=[prim(det3(rows)) for rows in combinations(mat,3)]
    for branch,tape in zip((F,G),tapes):
        eq=[]
        for f in minors:
            r=reduce_on(f,branch)
            if r and r not in eq:
                eq.append(r)
        assert len(eq)==50
        replay(tape,eq if branch==F else [branch]+eq)
    print('PASS additive ordinary transverse first form: the leading two-row cofactor is a unit at all AS phases')


if __name__=='__main__':
    check()
