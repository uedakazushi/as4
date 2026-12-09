#!/usr/bin/env python3
"""Bounded exact critical-pair check with shared monomial normal forms.

This is a different algorithm from the stopped repeated divisions: each
monomial is recursively normalized once. A finite-field gate is never a
characteristic-zero proof. Existing cubic confluence is a written dependency.
"""
import gzip,json,time
from functools import lru_cache
from first_I_double_cubic_generic_exclusion import Division
from first_I_reflected_regular_points import ROOT
from exact_parameter_fraction import ZERO,ONE,STATS

def run():
    start=time.monotonic();limit=600
    scratch=ROOT/'work/first_I_degree4_cached_confluence';scratch.mkdir(parents=True,exist_ok=True)
    path=ROOT/'research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz'
    engine=Division(json.loads(gzip.decompress(path.read_bytes())))
    def guard():
        if time.monotonic()-start>limit:raise TimeoutError('600-second cached algorithm budget')
    @lru_cache(None)
    def normal(m):
        guard()
        if m not in engine.reducers:return {m:ONE}
        j,shift=engine.reducers[m];out={}
        for mm,co in engine.G[j].items():
            if mm==engine.LM[j]:continue
            at=engine.add(mm,shift);assert engine.key(at)<engine.key(m)
            for t,c in normal(at).items():
                v=out.get(t,ZERO)-co*c
                if v:out[t]=v
                else:out.pop(t,None)
        return out
    done=[]
    for i in range(41):
        for j in range(i):
            lcm=tuple(max(a,b)for a,b in zip(engine.LM[i],engine.LM[j]))
            if sum(lcm)!=4 or not any(min(a,b)for a,b in zip(engine.LM[i],engine.LM[j])):continue
            guard();out={}
            for m,co in engine.spair(i,j).items():
                for t,c in normal(m).items():
                    v=out.get(t,ZERO)+co*c
                    if v:out[t]=v
                    else:out.pop(t,None)
            assert not out,('nonzero exact remainder',i,j)
            done.append([i,j]);print('CACHED_EXACT_DEGREE4',len(done),i,j,'cache',normal.cache_info().currsize,'seconds',time.monotonic()-start,flush=True)
    assert len(done)==172
    standard=next(m for m in engine.monomials[4]if m not in engine.reducers)
    assert normal(standard)=={standard:ONE}
    result={'status':'EXACT_ALL172_DEGREE4_PAIRS_ZERO_CUBIC_CONFLUENCE_ACCEPTED_DEPENDENCY',
            'pairs':done,'standard_quartics':sum(m not in engine.reducers for m in engine.monomials[4]),
            'normal_cache':normal.cache_info()._asdict(),'stats':STATS,'seconds':time.monotonic()-start}
    (scratch/'exact_report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],result['standard_quartics'],flush=True)

if __name__=='__main__':run()
