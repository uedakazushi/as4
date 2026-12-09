#!/usr/bin/env python3
from first_I_reflected_regular_points import archive
from first_I_factored_parameter_fraction import FF,PC,initialize,STATS
import first_I_factored_parameter_fraction as module
import argparse

ap=argparse.ArgumentParser();ap.add_argument('--modular-screen',action='store_true');args=ap.parse_args()
initialize(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'],screen=args.modular_screen);F=module.FACTORS;k,t=PC.gens();zero=[0]*len(F)
def ex(**kw):
    out=zero[:]
    for a,b in kw.items():out[int(a[1:])]=b
    return out
cases=[FF(),FF(1),FF(-1),FF(F[0]*(k+2),ex(f0=1)),FF(k-3,ex(f8=1)),FF(t+1,ex(f13=1)),FF(k+t,ex(f8=1,f13=1)),FF(F[8]*(t-2),ex(f8=2)),FF(7,ex(f0=1,f8=1))]
if args.modular_screen:cases.append(FF(PC.constant(1)/module.PRIME,ex(f0=1)))
count=0
for a in cases:
    for b in cases:
        before=(str(a.num),a.exponents,str(b.num),b.exponents)
        an,ad=a.pair();bn,bd=b.pair()
        for v,n,d in [(a+b,an*bd+bn*ad,ad*bd),(a-b,an*bd-bn*ad,ad*bd),(a*b,an*bn,ad*bd)]:
            vn,vd=v.pair();assert vn*d==n*vd;count+=1
            assert before==(str(a.num),a.exponents,str(b.num),b.exponents),'input fractions mutated'
            if args.modular_screen:
                actual=tuple(module.evaluate(v.num,j)for j in range(len(F)))
                assert all(cached is None or cached==direct for cached,direct in zip(v.values,actual)),('incorrect known modular cache',count)
assert cases[3].num==k+2 and not any(cases[3].exponents)
n,d=cases[6].pair();assert (n+1)*d!=n*d
if args.modular_screen:
    assert STATS['modular_skips']>0 and STATS['factor_cancellations']>0
    # Even an intentionally wrong nondivisibility cache can only retain
    # an unreduced fraction; it must not alter its exact rational value.
    fake=FF(F[8],ex(f8=1),values=(1,)*len(F));n,d=fake.pair();assert n==d
print('PASS_FIXED_DENOMINATOR_SUPPORT_EXACT_CROSS_PRODUCTS',count,STATS)
