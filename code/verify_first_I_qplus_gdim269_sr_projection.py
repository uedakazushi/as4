#!/usr/bin/env python3
"""Project the general qplus parent to a proper closed subset of the (s,r) plane."""
import gzip
import hashlib
import json
import resource
import signal
from functools import lru_cache
from pathlib import Path

from flint import fmpq, fmpq_mpoly_ctx, nmod_mpoly_ctx, nmod_poly
from verify_first_I_qplus_parent_dimension_two import BASE
from verify_first_I_qplus_parent_monic_ell_eight import CERT as EIGHT
from verify_first_I_qplus_parent_two_sites_jets import CERT as JETS

ROOT = Path(__file__).resolve().parents[1]
MOD = 65537
KV = 4079
SETS = ((0,1,2,3,4,5,10,7,8),(0,1,2,3,4,5,10,7,9),(0,2,3,6,8,9,10,11,13))
PINS = {'certificates/first_I_diagonal_general_qplus_h_zero_closed_H_AS_empty_positive_thirteen_linear_weights_global_h_zero_H_AS_unit_monic_X_quadratic.json.gz': '86c9a2798dd42b18055fcc65bb8dac8c30c276f0885a89a608d089981b89f19c', 'certificates/first_I_qplus_parent_monic_ell_eight.json.gz': 'b2f39fda7fa1d11263e4952178de0c8e523e149680998633b8b3cc3481a084e2', 'certificates/first_I_qplus_parent_two_sites_jets.json.gz': '569bf24b35e7c3e556324206b70e55f426327a20d2105f90b15464421d717b92'}


def max_assignment(weights):
    @lru_cache(None)
    def best(mask):
        i = mask.bit_count()
        if i == len(weights):
            return 0
        return max(w+best(mask|(1<<j)) for j,w in enumerate(weights[i]) if not mask&(1<<j))
    return best(0)


def determinant(rows, ctx):
    minors = {0:ctx.constant(1)}
    for row in rows:
        updated = {}
        for mask,entry in minors.items():
            for j,q in enumerate(row):
                if not mask&(1<<j):
                    sign = -1 if (mask>>j).bit_count()%2 else 1
                    nxt = mask | (1<<j)
                    updated[nxt] = updated.get(nxt,ctx.constant(0))+sign*entry*q
        minors = updated
    return minors[(1<<len(rows))-1]


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    for path in (BASE,EIGHT,JETS):
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == PINS[path]
    data = json.loads(gzip.decompress((ROOT/BASE).read_bytes()))
    packet = data['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    rows = packet['actual_original_physical_closed_Q']
    ctx = fmpq_mpoly_ctx.get(('n','s','r','l','k'))
    n,s,r,l,k = ctx.gens()
    f = k*k+2*k-1
    cp = nmod_mpoly_ctx.get(('n','l'),MOD)
    N,L = cp.gens()
    s0,r0 = 11,13
    top, ds, dl, modular = [], [], [], []
    for row in rows:
        tr, dr, el, mr = [], [], [], []
        for entry in row:
            assert not entry['imag'] and entry['den'] == [[[0,0,0,0,0],'1']]
            terms = {tuple(m):fmpq(c) for m,c in entry['real']}
            d = max(m[0]+m[3] for m in terms)
            dr.append(d)
            el.append(max(m[3] for m in terms))
            tr.append(ctx.from_dict({m:c for m,c in terms.items() if m[0]+m[3]==d}))
            z = {}
            for (a,b,c,e,h),val in terms.items():
                v = int(val.numerator)*pow(int(val.denominator),-1,MOD)
                z[a,e] = (z.get((a,e),0)+v*s0**b*r0**c*KV**h)%MOD
            mr.append(cp.from_dict(z))
        top.append(tr)
        ds.append(dr)
        dl.append(el)
        modular.append(mr)
    for idx,I in enumerate(SETS):
        assert max_assignment([ds[i] for i in I]) == (16,16,19)[idx]
        assert max_assignment([dl[i] for i in I]) == (14,14,17)[idx]
    for i in SETS[0]+SETS[1]:
        assert all(ds[i][j]==ds[i][0]-ds[1][0]+ds[1][j] for j in range(9))
    assert top[1][0]
    for i in (7,8,9):
        for j in range(9):
            product = top[i][j]*top[1][0]-top[i][0]*top[1][j]
            correction,remainder = divmod(product,f)
            assert not remainder and correction*f == product
    J = L**2+(r0+1)*(N-3)*L+r0*N**2-(r0**2+4*r0+1)*N+3*(r0**2+r0+1)
    qs = []
    for I in SETS:
        value = determinant([modular[i] for i in I],cp)
        q,rem = divmod(value,L**2*J**2)
        assert not rem and q*L**2*J**2 == value
        qs.append(q)
    assert [(q.degrees()[1],max(sum(m) for m in q.to_dict())) for q in qs]==[(8,8),(8,8),(11,12)]
    A = (1+r0+pow(r0,-1,MOD))%MOD
    B = (1+s0*pow(r0,-1,MOD)+r0*pow(s0,-1,MOD))%MOD
    beta = (-(s0-r0)*(s0-r0**2)*pow(s0*r0,-1,MOD))%MOD
    x = nmod_poly([0,1],MOD)
    projs = []
    for q in qs[1:]:
        h = qs[0].resultant(q,1)
        assert h and h.degrees()[1]==0
        cs = h.to_dict()
        v = nmod_poly([int(cs.get((j,0),0)) for j in range(int(h.degrees()[0])+1)],MOD)
        z,rem = divmod(v,(x-A)**4*(x-B)**4)
        assert not rem
        projs.append(z)
    u,v = projs
    assert (u.degree(),v.degree()) == (56,88)
    # The second polynomial is padded to its a priori degree 96.
    general = int(u.resultant(v))*pow(int(u.leading_coefficient()),96-v.degree(),MOD)%MOD
    vertical = []
    for nt,lt in ((A,0),(B,beta)):
        pair=[]
        for q in qs[:2]:
            coeff = q.subs({'n':nt}).to_dict()
            h = nmod_poly([int(coeff.get((0,j),0)) for j in range(9)],MOD)
            z,rr = divmod(h,(x-lt)**2)
            assert not rr and z.degree()==6
            pair.append(z)
        vertical.append(int(pair[0].resultant(pair[1])))
    assert (general,vertical)==(28923,[58464,23361])
    print(f"PASS general qplus projects to a proper (s,r) plane curve; determinants {general},{vertical}")


if __name__=="__main__":
    verify()
