#!/usr/bin/env python3
"""An unrestricted fibre at any fixed (u,A) has dimension at most one."""
import gzip
import hashlib
import json
import math
import resource
import signal
import time
from pathlib import Path

from flint import fmpq_mat, fmpq_mpoly_ctx, fmpz, fmpz_mpoly_ctx

import first_I_gdim289_parent_infinity as geo
import first_I_gdim294_fixed_rays as rays
import verify_first_I_gdim280_parent_dimension as bounds
import verify_first_I_gdim280_unrestricted_parent as source
import verify_first_I_gdim291_parent_dimension_two as parent

EXTRA = ((1,2,3,4,5,6,10,11,14),(2,4,5,6,9,10,11,13,14),
         (0,2,4,5,6,9,10,12,14),(2,3,4,6,9,10,11,13,14),
         (0,3,4,5,6,9,11,12,14),geo.I,geo.K,parent.SEVEN,
         (0,2,3,4,5,7,11,13,14),(0,2,3,4,5,6,8,10,11),parent.TEN,parent.ELEVEN)
NUM = fmpq_mpoly_ctx.get(("v","y","t"))
V,Y,T = NUM.gens()
RING = fmpz_mpoly_ctx.get(NUM.names())
v,y,t = RING.gens()
GATES = (v,t,t-1,y*y-t,y-1)
PATH = Path(__file__).resolve().parents[1]/"certificates"/"first_I_gdim294_finite_slopes.json.gz"


def primitive(p):
    assert p
    return bounds.checked(p//p.content())


def integral(p):
    den = math.lcm(*(int(q.denominator) for q in p.coeffs()))
    return primitive(RING.from_dict({m:int((den*q).numerator) for m,q in p.to_dict().items()}))


def slope_sources(rows):
    matrix = parent.leading(rows)
    cache = {ix:parent.invariant_form(matrix,ix) for ix in dict.fromkeys((geo.J,geo.K,geo.I)+EXTRA)}
    j0,k0 = [cache[ix].subs({"x":0}) for ix in (geo.J,geo.K)]
    assert bounds.integral_factor(j0.gcd(k0))==(parent.S-1)**3
    sources = []
    ys = []
    for ix in (geo.J,geo.K,geo.I)+EXTRA:
        f = cache[ix]
        d = f.degrees()[1]
        shift = max(r-i for i,s,r in f.monoms())
        assert shift<=0
        q = sum((c*V**i/2**i*(1+T)**s*(1-T)**(d-s)*(Y-T)**(i-r-shift)*(Y+T)**r
                 for (i,s,r),c in f.to_dict().items()), NUM.constant(0))
        for unit in (V,T,1-T,1+T,Y-T,Y+T,Y-1):
            while not q%unit:
                q //= unit
        for parity in (0,1):
            h = NUM.from_dict({(i,j,(k-parity)//2):c for (i,j,k),c in q.to_dict().items() if k%2==parity})
            if not h:
                continue
            for g in (V,T,T-1,Y*Y-T,Y-1):
                while not h%g:
                    h //= g
            h /= h.leading_coefficient()
            if h in ys:
                continue
            ys.append(h)
            rev = NUM.from_dict({(h.degrees()[0]-i,j,k):c for (i,j,k),c in h.to_dict().items()})
            sources.append(integral(rev))
    assert len(sources)==26
    return sources


def weights(polys,axis,codes):
    monoms = [(c%32,(c//32)%32,c//1024) for c in codes]
    n = len(polys)-1
    assert n==len(monoms) and n<=150
    inputs = [p%GATES[axis] if axis>=0 else p for p in polys]
    a = fmpq_mat([[p[m] for p in inputs[:-1]] for m in monoms])
    b = fmpq_mat([[-inputs[-1][m]] for m in monoms])
    w,den = a.solve(b,algorithm="dixon" if n>=18 else "fflu").numer_denom()
    out = [w[i,0] for i in range(n)]+[den]
    assert max(abs(c).bit_length() for c in out)<=40000
    return out


def combine(polys,ws):
    val = RING.constant(0)
    for p,w in zip(polys,ws):
        val = bounds.checked(val+bounds.checked(w*p))
    return primitive(val)


def terminal_membership(polys,columns):
    """Compare non-target coefficients in four bounded integer identities."""
    target = v*t*(t-1)**6
    monomial = (1,0,7)
    assert target[monomial]==1 and len(polys)==len(columns)==167
    fixed = [p[monomial] for p in polys]
    differences = [bounds.checked(p-c*target) for p,c in zip(polys,fixed)]
    radix = 2**16000
    prime = 65537
    carry = RING.constant(0)
    target_coefficient = 0
    peak = 0
    for j,weights in enumerate(zip(*columns)):
        assert j<4
        ws = [fmpz(int(h,16)) for h in weights]
        assert all(abs(w)<radix for w in ws)
        target_coefficient=(target_coefficient+pow(radix,j,prime)*
                            sum(int(w%prime)*int(c%prime) for w,c in zip(ws,fixed)))%prime
        for w,q in zip(ws,differences):
            prod=bounds.checked(w*q)
            carry=bounds.checked(carry+prod)
            peak=max(peak,max((abs(a).bit_length() for a in prod.coeffs()),default=0),
                     max((abs(a).bit_length() for a in carry.coeffs()),default=0))
        if j<3:
            assert all(not a%radix for a in carry.coeffs())
            carry//=radix
    assert all(len(row)==4 for row in columns) and not carry and target_coefficient
    print("Terminal coefficient bound",peak,"nonzero residue",target_coefficient,flush=True)


def run_dag(sources):
    assert hashlib.sha256(PATH.read_bytes()).hexdigest()=="dc29b628eb9a5c97f72b6dd913ac05016074c5b24dcfeb44943ae176d7ccc1ee"
    with gzip.open(PATH,"rt") as io:
        packet = json.load(io)
    assert len(packet)==540
    pool = []
    for i,node in enumerate(packet):
        if i in (0,180,360,539):
            signal.alarm(120)
        kind,*args = node
        if kind=="source":
            p = sources[args[0]]
        elif kind=="multiply":
            p = primitive(pool[args[0]]*RING.gen(args[1]))
        elif kind=="divide":
            p,rem = divmod(pool[args[0]],GATES[args[1]])
            assert not rem
            p = primitive(p)
        elif kind in ("weights","solve"):
            selected = [pool[j] for j in args[0]]
            ws = args[1] if kind=="weights" else weights(selected,args[1],args[2])
            p = combine(selected,ws)
        else:
            assert kind=="terminal" and i==len(packet)-1
            terminal_membership([pool[j] for j in args[0]],args[1])
            break
        pool.append(p)


def main():
    start = time.monotonic()
    cap = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
    signal.alarm(120)
    raw = source.source_matrix()
    sources = slope_sources(raw)
    run_dag(sources)
    signal.alarm(120)
    rays.check(raw)
    signal.alarm(0)
    assert time.monotonic()-start<600
    print("PASS: every unrestricted fixed (u,A) parent and phase fibre has dimension at most one")


if __name__=="__main__":
    main()
