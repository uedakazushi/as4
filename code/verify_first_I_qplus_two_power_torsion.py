#!/usr/bin/env python3
"""Exclude s of any two-power order at least eight on the normalized q-plus chart."""
import hashlib
import json
import math
import resource
import signal
import time

from flint import fmpz, nmod_mpoly_ctx, nmod_poly
from first_I_reflected_regular_points import archive
from verify_first_I_qplus_gdim275_reciprocal_empty import interpolation
from verify_first_I_qplus_structural269_r1_order import CERT, SHA

P = 786433
FIELD = nmod_mpoly_ctx.get(('n','r','ell'),P)
N,R,L = FIELD.gens()
X = nmod_poly([0,1],P)
RESIDUAL_BOUND = 17815


def section(packet,s,k,swapped=False):
    powers = [pow(s,j,P) for j in range(18)]
    native = []
    for matrix in packet:
        terms = {}
        for i,j,h,e,a,b in matrix:
            m = i,h,e
            terms[m] = (terms.get(m,0)+(a+k*b)*powers[j])%P
        native.append(FIELD.from_dict(terms))
    if swapped:
        native[0],native[1] = native[1],native[0]
    assert [f.degrees()[2] for f in native]==[8,8,11]
    a = R*N-R**2-R-1
    b = s*R*N-s*R-s*s-R**2
    divisor = a**4*b**4*R**25*(R-1)**4*(R-s)**4
    projected = []
    for f in native[1:]:
        q,rem = divmod(native[0].resultant(f,2),divisor)
        assert not rem
        projected.append(q)
    assert [f.degrees() for f in projected]==[(56,143,0),(88,202,0)]
    return projected


def coefficients(section):
    out = []
    for f in section:
        d,e,_ = f.degrees()
        data = f.to_dict()
        out.append([nmod_poly([int(data.get((i,j,0),0)) for j in range(e+1)],P)
                    for i in range(d+1)])
    return out


def project(packet,s,k):
    # The true outer projection has degree at most 21395 before removing these monic factors.
    rows = coefficients(section(packet,s,k))
    values = []
    for r in range(2,21395+3):
        f,g = [nmod_poly([int(q(r)) for q in row],P) for row in rows]
        a,b = f.degree(),g.degree()
        value = 0
        if f and g and (a==56 or b==88):
            value = int(f.resultant(g))*pow(int(f.leading_coefficient()),88-b,P)
            value *= pow(int(g.leading_coefficient()),56-a,P)
        values.append(value%P)
    outer = interpolation(values,P)
    divisor = X**2916*(X-1)**162*(X-s)**178*(X**2-s)**162
    h,rem = divmod(outer,divisor)
    assert not rem and h.degree()<=RESIDUAL_BOUND and h[0]
    return h


def check_residue(packet,s,k):
    h = project(packet,s,k)
    reverse = project(packet,pow(s,-1,P),k).reverse(degree=RESIDUAL_BOUND)
    assert reverse.degree()==RESIDUAL_BOUND
    common = h.gcd(reverse)
    if common.degree()==0:
        return
    # In this field all roots of r^3=-s^2 are rational for these two-power s.
    rows = coefficients(section(packet,s,k,swapped=True))
    for f,_ in common.factor()[1]:
        assert f.degree()==1
        r = (-int(f[0])*pow(int(f[1]),-1,P))%P
        assert r*(r-1)*(r-s)%P != 0
        a,b = [nmod_poly([int(q(r)) for q in row],P) for row in rows]
        assert a.degree()==56 and b.degree()==88 and a.gcd(b).degree()==0


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    start = time.monotonic()
    assert fmpz(P).is_prime() and P-1==3*2**18
    generator = 2
    while pow(generator,(P-1)//2,P) != P-1:
        generator += 1
    top = pow(generator,3,P)
    assert pow(top,2**17,P)==P-1
    root8 = pow(top,2**15,P)
    k = (root8+pow(root8,-1,P)-1)%P
    assert (k*k+2*k-1)%P==0
    packet = archive(CERT)
    assert hashlib.sha256(json.dumps(packet,separators=(',',':')).encode()).hexdigest()==SHA
    for e in range(3,19):
        for a in (1,3):
            remaining = math.floor(start+600-time.monotonic())
            assert remaining>0
            signal.alarm(min(remaining,120))
            s = pow(top,a*2**(18-e),P)
            eighth = pow(s,2**(e-3),P)
            expected = (1 if a==1 else -1)*(k+1)
            assert (eighth+pow(eighth,-1,P)-expected)%P==0
            check_residue(packet,s,k)
            print(f'PASS order 2^{e}, embedding {a}',flush=True)
    assert time.monotonic()-start < 600
    # phi(2^e)/[K:Q] is already too large at e=19.
    assert 2**17>115770
    print('PASS all primitive two-power orders from eight onwards')


if __name__=='__main__':
    verify()
