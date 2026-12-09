#!/usr/bin/env python3
"""Reciprocal unrestricted intrinsic ratios from the two physical nil pairings."""
import gzip
import hashlib
import itertools
import json
import resource
import signal

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_ex277_other_nil_phase_units import (
    ROOT, CYCLIC, PINS, CONTEXT, GAUSSIAN, ZERO, n, u, A, C, k, imaginary,
    archive, cyclic_entry, parent_rows,
)
from verify_first_I_strategy271_ell_ray_finite import exact


SOURCE = ('first_I_diagonal_global_nonexceptional_parent_physical_beta_AS_unit_all15_'
          'original_Q_main_P_beta_square_linear_affine_three_phase_qplus_closed_units.json.gz')
SOURCE_SHA = 'edad38f6403bb1ab1641cf8cd0cf8ac4263ae47a0303285b4c87bf3210419c9b'


def primary_parent_rows():
    original = archive(CYCLIC)['fresh_original_global_cyclic_twelve_source']
    frame = [[cyclic_entry(x) for x in row] for row in original['actual_original_F']]
    alternating = [tuple(map(cyclic_entry,row)) for row in original['actual_original_twelve_C_source']]
    # This integral primary nil is u times (0,1,-1/u,0).
    L = {j:[u*frame[4+j][i]-frame[8+j][i] for i in range(12)] for j in (0,2,3)}
    pairs = list(zip(itertools.combinations(range(12),2),alternating))
    return [[sum(((L[i][a]*L[j][b]-L[i][b]*L[j][a])*w[h]
                  for (a,b),w in pairs),ZERO)%GAUSSIAN for h in range(12)]
            for i,j in ((2,3),(3,0),(0,2))]


def actual_rows(matrix,phases):
    rows=[]
    for m in matrix:
        row=[]
        for col in zip(*phases):
            p=sum((a*b for a,b in zip(m,col)),ZERO)%GAUSSIAN
            re=CONTEXT.from_dict({e:c for e,c in p.to_dict().items() if e[5]==0})
            assert p==(1-imaginary)*re
            row.append(re)
        rows.append(row)
    return rows


def check():
    payload=(ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(payload).hexdigest()==SOURCE_SHA
    assert hashlib.sha256((ROOT/CYCLIC).read_bytes()).hexdigest()==PINS[CYCLIC]
    phase=json.loads(gzip.decompress(payload))['fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps']
    phase=[[fmpq_mpoly(q,CONTEXT) for q in row] for row in phase['actual_original_raw_twelve_phase_map_in_x0_x1_x2_b']]
    primary=actual_rows(primary_parent_rows(),phase)
    other=actual_rows(parent_rows(),phase)
    unit=(k*k-1)*A*A*u**4*(u*u-1)**3
    assert primary==[[ZERO,ZERO,ZERO,unit*u*s/2] for s in (A,C,CONTEXT.constant(1))]
    assert other[0]==[ZERO,unit,ZERO,unit/2]
    assert [u*q for q in other[2]]==[unit*(1-u**4),-unit*u*u,ZERO,-unit*(u*u+u*A/2)]
    scalar=A*(u*u-1)**2*u**4
    co=[exact(q,scalar) for q in other[1]]
    assert not co[2]

    Q=fmpq_mpoly_ctx.get(('n','u','A','C','k','a','c','delta'))
    N,U,AA,CC,K,aa,cc,d=Q.gens()
    def lift(p):
        assert all(m[5]==0 for m in p.to_dict())
        return Q.from_dict({m[:5]+(0,0,0):v for m,v in p.to_dict().items()})
    v0,v1,_,v3=map(lift,co)
    x0n,x0d=d*(1+U*aa)+U*(U+AA),2*(1-U**4)
    x1n,x1d=aa*d-U,2*U
    den=AA*(U*U-1)*(K*K-1)
    lhs=(2*U*(v0*x0n*x1d+v1*x1n*x0d+v3*x0d*x1d)-d*cc*x0d*x1d*den)
    E=N*U*AA-N*AA**2+(U**2-1)*AA*CC+U*AA**3-1
    B=(N*U**2*AA*aa-N*U*AA-U**2*AA*CC+(U**2-1)*AA*cc
       +U**2*CC*aa+U**2-U*AA**2*aa)
    assert lhs==4*U*(U**4-1)*(d*(K*K-1)*B+2*U*U*K*E)
    def reciprocal(p):
        return Q.from_dict({(n,2-u,a,c,k,A,C,d):q for (n,u,A,C,k,a,c,d),q in p.to_dict().items()})
    E1,B1=reciprocal(E),reciprocal(B)
    # On the common-parent-plane divisor A=a, the reciprocal factors multiply equally.
    assert not (B*B1-E*E1)%(AA-aa)
    for p in [lhs,E,B,E1,B1]:
        assert len(p)<100000 and p.total_degree()<=100 and max(q.height_bits()for q in p.coeffs())<=40000


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    check()
    print('PASS unrestricted reciprocal nil-parent equation, checked from both original contractions and all four physical phase columns.')
