#!/usr/bin/env python3
"""Exact char0 truncated Buchberger check using a fixed, already verified G41.

This check neither constructs G41 nor proves AS regularity. Membership of
all41 generators in the original quadratic ideal remains a written dependency.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

from first_I_double_cubic_generic_exclusion import Division
from diagnose_first_I_A0_root import ROOT


def check(scratch, singular):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    path=ROOT/'research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz'
    candidate=json.loads(gzip.decompress(path.read_bytes()))
    engine=Division(candidate)
    def monomial(m):
        return '*'.join('w'+str(i)+('^'+str(a) if a>1 else '') for i,a in enumerate(m) if a) or '1'
    generators=['+'.join('('+text+')*('+monomial(m)+')' for m,text in f) for f in candidate['generators']]
    text='ring R=(0,k,tau),('+','.join('w'+str(j) for j in candidate['variable_priority'])+'),dp;\n'
    text+='ideal G='+','.join(generators)+';\nint i;for(i=1;i<=41;i++){G[i]=G[i]/leadcoef(G[i]);}\n'
    pairs=[]
    for i in range(41):
        for j in range(i):
            lm=tuple(max(a,b) for a,b in zip(engine.LM[i],engine.LM[j]))
            if sum(lm)<=4 and any(min(a,b) for a,b in zip(engine.LM[i],engine.LM[j])):
                pairs.append((i,j,lm))
    assert len(pairs)==222
    text+='poly sp;poly rem;\n'
    for at,(i,j,lm) in enumerate(pairs):
        text+='sp=('+monomial(engine.sub(lm,engine.LM[i]))+')*G['+str(i+1)+']-('+monomial(engine.sub(lm,engine.LM[j]))+')*G['+str(j+1)+'];\n'
        text+='rem=reduce(sp,G);if(rem!=0){"FAIL_NONZERO_PAIR_'+str(at)+'";quit;}\n'
        text+='"PASS_EXACT_PAIR_'+str(at)+'";\n'
    standard=next(m for m in engine.monomials[4] if m not in engine.reducers)
    sm=monomial(standard)
    text+='rem=reduce('+sm+',G);if(rem!=('+sm+')){"FAIL_NEGATIVE_CONTROL";quit;}\n'
    text+='"NEGATIVE_CONTROL_REJECTED";"PASS_EXACT_ALL222_TRUNCATED_G41";quit;\n'
    script=scratch/'all222.sing';script.write_text(text)
    result=subprocess.run([singular,'-q',str(script)],capture_output=True,text=True,timeout=180)
    (scratch/'all222.out').write_text(result.stdout+result.stderr)
    assert result.returncode==0 and 'PASS_EXACT_ALL222_TRUNCATED_G41' in result.stdout, result.stdout[-2000:]
    assert result.stdout.count('PASS_EXACT_PAIR_')==222 and 'NEGATIVE_CONTROL_REJECTED' in result.stdout
    report={'status':'EXACT_CHAR0_ALL222_TRUNCATED_G41_CRITICAL_PAIRS_ZERO','coefficient_field':'QQ(k,tau)',
            'pairs':222,'standard_quartics':sum(m not in engine.reducers for m in engine.monomials[4]),
            'negative_control':'REJECTED','candidate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'script_sha256':hashlib.sha256(script.read_bytes()).hexdigest(),'seconds':time.monotonic()-start,
            'limitations':['Requires existing proof that G41 belongs to and generates the original Q ideal.',
                           'No AS regularity claim.']}
    (scratch/'exact_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS_EXACT_SINGULAR_ALL222_G41',report,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_degree4_singular')
    ap.add_argument('--singular',default=os.environ.get('AS4_SINGULAR','Singular'))
    args=ap.parse_args();check(args.scratch.resolve(),args.singular)
