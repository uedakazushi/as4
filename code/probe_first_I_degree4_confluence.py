#!/usr/bin/env python3
"""Discovery gate for the generic G41 truncated degree-four rank argument.

A finite-point nonzero remainder rejects this proposed rank upper argument.
Finite-point zero remainders alone do not prove characteristic-zero confluence.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import time

from first_I_double_cubic_generic_exclusion import Division, point
from diagnose_first_I_A0_root import ROOT


def probe(scratch, exact=False):
    start=time.monotonic()
    path=ROOT/'research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz'
    engine=Division(json.loads(gzip.decompress(path.read_bytes())))
    p=1009
    gg=[{m:point(c) for m,c in f.items() if point(c)} for f in engine.G]
    pairs=[]
    for i in range(41):
        for j in range(i):
            lcm=tuple(max(a,b) for a,b in zip(engine.LM[i],engine.LM[j]))
            if sum(lcm)<=4 and any(min(a,b) for a,b in zip(engine.LM[i],engine.LM[j])):
                pairs.append((i,j,lcm))
    bad=[]
    for i,j,lcm in pairs:
        a,b=engine.sub(lcm,engine.LM[i]),engine.sub(lcm,engine.LM[j])
        f={engine.add(m,a):c for m,c in gg[i].items()}
        for m,c in gg[j].items():
            at=engine.add(m,b);v=(f.get(at,0)-c)%p
            if v:f[at]=v
            else:f.pop(at,None)
        while f:
            options=[m for m in f if m in engine.reducers]
            if not options:break
            m=max(options,key=engine.key);h,shift=engine.reducers[m];c=f.pop(m)
            for mm,co in gg[h].items():
                if mm==engine.LM[h]:continue
                at=engine.add(mm,shift);v=(f.get(at,0)-c*co)%p
                if v:f[at]=v
                else:f.pop(at,None)
        if f:bad.append({'pair':[i,j],'remainder':[[m,c] for m,c in sorted(f.items())]})
    result={'status':'FINITE_POINT_DEGREE4_CONFLUENCE_GATE_ONLY','point':[8,9],
            'prime':p,'pairs':len(pairs),'nonzero_remainders':bad,
            'candidate_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    scratch.mkdir(parents=True,exist_ok=True)
    (scratch/'finite_gate.json').write_text(json.dumps(result,indent=2)+'\n')
    print('DEGREE4_FINITE_GATE',len(pairs),'nonzero',len(bad),'seconds',time.monotonic()-start,flush=True)
    if exact:
        assert not bad,'proposed generic degree4 rank upper argument fails; do not lift it'
        for at,(i,j,lcm) in enumerate(pairs):
            assert not engine.reduce(engine.spair(i,j),'all-degree4-'+str(at)),(i,j)
            if at%10==0:print('EXACT_DEGREE4_PAIRS',at,'of',len(pairs),'seconds',time.monotonic()-start,flush=True)
        result['status']='EXACT_ALL_TRUNCATED_DEGREE4_CRITICAL_PAIRS_ZERO'
        result['standard_quartics']=len([m for m in engine.monomials[4] if m not in engine.reducers])
        result['seconds']=time.monotonic()-start
        (scratch/'exact_gate.json').write_text(json.dumps(result,indent=2)+'\n')
        print('PASS_EXACT_TRUNCATED_DEGREE4',result['standard_quartics'],result['seconds'],flush=True)
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_degree4_confluence')
    ap.add_argument('--exact',action='store_true')
    args=ap.parse_args()
    probe(args.scratch.resolve(),args.exact)
