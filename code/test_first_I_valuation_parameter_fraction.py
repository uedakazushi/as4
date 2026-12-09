#!/usr/bin/env python3
from first_I_reflected_regular_points import archive
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF,PC,STATS

base.initialize(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'],screen=True);F=base.FACTORS;k,t=PC.gens();zero=[0]*len(F)
def val(**kw):
    out=zero[:]
    for a,b in kw.items():out[int(a[1:])]=b
    return out
cases=[VF(),VF(1),VF(-1),VF(F[0]*(k+2),val(f0=-1)),VF(k-3,val(f8=-1)),VF(t+1,val(f13=-1)),VF(k+t,val(f8=-1,f13=-1)),VF(F[8]*(t-2),val(f8=-2)),VF(F[8]*(k+2)),VF(PC.constant(1)/base.PRIME,val(f0=-1))]
count=0
for a in cases:
    for b in cases:
        before=(str(a.num),a.valuations,str(b.num),b.valuations);an,ad=a.pair();bn,bd=b.pair()
        for c,n,d in [(a+b,an*bd+bn*ad,ad*bd),(a-b,an*bd-bn*ad,ad*bd),(a*b,an*bn,ad*bd)]:
            cn,cd=c.pair();assert cn*d==n*cd;assert before==(str(a.num),a.valuations,str(b.num),b.valuations)
            direct=tuple(base.evaluate(c.num,j)for j in range(len(F)));assert all(v is None or v==w for v,w in zip(c.values,direct));count+=1
assert cases[8].valuations[8]==1 and cases[8].num==k+2
c=cases[8]*VF(1,val(f8=-1));assert c.num==k+2 and not any(c.valuations)
n,d=cases[6].pair();assert(n+1)*d!=n*d
print('PASS_SIGNED_PARAMETER_VALUATIONS_ALL300_EXACT_CROSS_PRODUCTS_CACHES_AND_IMMUTABLE_INPUTS',count,STATS)
