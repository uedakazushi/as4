#!/usr/bin/env python3
"""Certify a necessary plane conic from nine actual b=S rows and their cofactors."""
import gzip
import hashlib
import json
import resource
import signal

from flint import fmpz_mat, fmpz_mpoly_ctx
import verify_first_I_qplus_bS_parentdimension_finite as plane

WITNESS = "first_I_qplus_bS_parentdimension_cofactor_conic.json.gz"
SHA256 = "f3ed950d296bccbbcbe3f1543b6a35f8ae76818af6fcae2e9231bccd9e45c914"


def gate(s,r):
    return s**2*r**25*(s-1)**6*(s+1)**7*(s-r)**2*(s-r*r)**2


def grid(rows, quotients):
    bounds = [sum(max(m[i] for entry in row for m in entry) for row in rows) for i in (0,1)]
    assert bounds == [55,67]
    assert all(len(row)==10 for row in rows) and len(rows)==9
    assert all(h <= 1 for row in rows for entry in row for a,b,h in entry)
    weights = plane.projection_weights()
    for s in range(2,58):
        partial = []
        for qq in quotients:
            col = [[0]*18 for _ in range(2)]
            for i,j,h,c in qq:
                col[h][j] += s**i*c
            partial.append(col)
        evaluated = []
        for row in rows:
            coefficients = []
            for entry in row:
                v = {}
                for (a,b,h),c in entry.items():
                    v[b,h] = v.get((b,h),0)+c*s**a
                coefficients.append([(b,h,c) for (b,h),c in v.items()])
            evaluated.append(coefficients)
        for r in range(61,129):
            powers = [r**i for i in range(18)]
            pair = []
            for row in evaluated:
                entries = []
                for entry in row:
                    low,high = 0,0
                    for b,h,c in entry:
                        if h:
                            high += c*powers[b]
                        else:
                            low += c*powers[b]
                    entries.append((low,high))
                pair.append(entries)
            computed = [[0,0] for _ in range(3)]
            for k,(lo,hi) in enumerate(weights):
                matrix = [[c+d*k for c,d in row] for row in pair]
                for i,j in enumerate((1,2,3)):
                    value = int(fmpz_mat([row[:j]+row[j+1:] for row in matrix]).det())
                    computed[i][0] += value*lo
                    computed[i][1] += value*hi
            scale = plane.DEN*gate(s,r)
            expected = [[scale*sum(x*v for x,v in zip(powers,c)) for c in q] for q in partial]
            assert computed == expected


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    witness = (plane.base.ROOT/"certificates"/WITNESS).read_bytes()
    assert hashlib.sha256(witness).hexdigest() == SHA256
    data = json.loads(gzip.decompress(witness))
    polys = plane.native_sources()
    s0,r0,k0 = plane.base.s,plane.base.r,plane.base.k
    pivot = plane.base.coefficient(plane.base.coefficient(polys[0],2,0),4,2)
    assert pivot == -8*(2*k0-1)*(s0-r0)**2*(s0-r0**2)**2
    rows = plane.coefficient_rows(polys)[:9]
    qs = data["cofactor_quotients"]
    assert len(qs)==3 and all(0<=a<=21 and 0<=b<=17 and h in (0,1)
                              for q in qs for a,b,h,c in q)
    grid(rows,qs)
    ctx = fmpz_mpoly_ctx.get(("s","r","k"))
    s,r,k = ctx.gens()
    def decode(z):
        return ctx.from_dict({(a,b,h):c for a,b,h,c in z})
    q0,q1,q2 = map(decode,qs)
    conic = decode(data["primitive_conic"])
    scale = 134217728*r**2*(s-r)*(s-r**2)*(s+1)**2
    residual = q1**2-q0*q2-scale*conic
    correction,rest = divmod(residual,k*k+2*k-1)
    assert not rest and correction*(k*k+2*k-1)==residual
    assert conic.degrees()==(34,27,1) and len(conic)==1388
    assert max(2*a+b for a,b,h in conic.to_dict())==72
    print("PASS b=s+1 necessary plane conic; exact 56 x 68 grid, bidegree (34,27), physical degree 72")


if __name__=="__main__":
    verify()
