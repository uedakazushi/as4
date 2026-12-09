#!/usr/bin/env python3
"""The two unrestricted true nil-parents have a six-row affine matching test."""
import gzip
import hashlib
import json
import resource
import signal

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_strategy271_ell_ray_finite import exact
from verify_first_I_strategy279_reciprocal_nil_parents import ROOT, SOURCE, SOURCE_SHA


Q=fmpq_mpoly_ctx.get(('n','u','A','C','k','a','c','j'))
n,u,A,C,k,a,c,j=Q.gens()
one,zero=Q.constant(1),Q.constant(0)
IDS=(1,2,8,9,10,11)


def reciprocal(f,power):
    # Multiply by u^power after exchanging the two parents and replacing u by 1/u.
    return Q.from_dict({(m,power-b,h,l,t,A,C,k):v for (m,b,A,C,k,h,l,t),v in f.to_dict().items()})


def projected_forms():
    buf=(ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(buf).hexdigest()==SOURCE_SHA
    src=json.loads(gzip.decompress(buf))
    phase=src['fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps']['actual_original_raw_twelve_phase_map_in_x0_x1_x2_b']
    R=[[fmpq_mpoly(t,Q) for t in row] for row in phase]
    VA=[-2*one,zero,2*A**2,2*A,zero,zero,A,one,zero,A**2,-2*A**4,-2*A**3]
    Va=[-2*one,zero,2*a**2,2*a,zero,zero,a,one,zero,a**2,-2*a**4,-2*a**3]
    pure_unit=(k*k-1)*A*u*(u*u+1)*(u-1)**2*(u+1)**2
    assert [r[2] for r in R]==[pure_unit*v for v in VA]
    assert VA[7]*Va[6]-VA[6]*Va[7]==a-A

    G=(k*k-1)*A*A*(u*u-1)**3
    common=(u**4-1)*u
    denominator=exact(2*(1-u**4)*u*G,common)
    P0=[exact(r[0]*u*u*(u+A)-r[1]*u*(1-u**4)+2*u*(1-u**4)*r[3],common) for r in R]
    P1=[exact(r[0]*u*(1+u*a)+r[1]*(1-u**4)*a,common) for r in R]
    assert denominator==-2*G
    deg=max(int(p.degrees()[1]) for p in [denominator]+P0+P1)
    second_den=reciprocal(denominator,deg)
    G0=(u*u-1)**3
    W=[exact(x*second_den-reciprocal(y,deg)*denominator,G0) for x,y in zip(P0,P1)]
    T=[exact(y*second_den-reciprocal(x,deg)*denominator,G0) for x,y in zip(P0,P1)]

    def residual(v):
        return [(A-a)*q-(VA[i]-Va[i])*v[6]-(A*Va[i]-a*VA[i])*v[7]
                for i,q in enumerate(v)]

    L,R=residual(W),residual(T)
    assert [i for i,(p,q) in enumerate(zip(L,R)) if p or q]==list(IDS)
    rows=[]
    for i,e in zip(IDS,(2,1,2,1,0,1)):
        d=A*a*(A-a)*u**e
        rows.append((exact(L[i],d),exact(R[i],d)))
    assert [max(len(p),len(q)) for p,q in rows]==[74,320,108,304,916,584]
    for p,q in rows:
        assert p and q
        for f in (p,q):
            assert f.total_degree()<=100 and len(f)<100000
            assert max(t.height_bits() for t in f.coeffs())<=40000
    return rows


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    projected_forms()
    print('PASS unrestricted joint nil-parent rank and phase projection: pure columns, all 12 matching rows, and six affine residuals.')


if __name__=='__main__':
    main()
