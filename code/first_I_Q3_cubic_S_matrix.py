#!/usr/bin/env python3
"""All50 DEGREE-THREE S traces,with the22 cubic coefficients retained.

Four arithmetic processes,30s per pair,600s stage. This never resumes
the stopped222 degree-four critical pairs or changes the fixed backend.
"""
import hashlib,json,multiprocessing as mp,signal,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_double_cubic_generic_exclusion import Division
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF

ENGINE=None;OUTPUT=None
def worker(job):
    i,j=job;start=time.monotonic();path=OUTPUT/f'pair_{i:02d}_{j:02d}.json'
    def expired(a,b):raise TimeoutError('30-second cubic S-trace budget')
    signal.signal(signal.SIGALRM,expired);signal.alarm(30)
    try:
        z=VF();lc=tuple(max(a,b)for a,b in zip(ENGINE.LM[i],ENGINE.LM[j]));si=ENGINE.sub(lc,ENGINE.LM[i]);sj=ENGINE.sub(lc,ENGINE.LM[j]);f={ENGINE.add(m,si):c for m,c in ENGINE.G[i].items()}
        for m,c in ENGINE.G[j].items():a=ENGINE.add(m,sj);v=f.get(a,z)-c;f[a]=v if v else z
        f={m:c for m,c in f.items()if c};trace={};steps=0
        while f:
            options=[m for m in f if m in ENGINE.reducers];assert options,'nonzero cubic standard remainder';m=max(options,key=ENGINE.key);h,shift=ENGINE.reducers[m];assert h<37;c=f.pop(m);key=h,shift;trace[key]=trace.get(key,z)+c
            for mm,co in ENGINE.G[h].items():
                if mm==ENGINE.LM[h]:continue
                a=ENGINE.add(mm,shift);v=f.get(a,z)-c*co
                if v:f[a]=v
                else:f.pop(a,None)
            steps+=1;assert steps<=10000 and time.monotonic()-start<30
        B=[trace.get((h,(0,)*9),z).encode()for h in range(15,37)];report={'status':'EXACT_CUBIC_S_POSITIVE_TRACE','pair':[i,j],'lcm':list(lc),'trace':[[h,list(shift),c.encode()]for(h,shift),c in sorted(trace.items())if c],'cubic_coefficients':B};raw=(json.dumps(report,indent=2)+'\n').encode();assert len(raw)<=64*1024*1024;path.write_bytes(raw);signal.alarm(0);return{'pair':[i,j],'status':report['status'],'steps':steps,'seconds':time.monotonic()-start,'bytes':len(raw),'file':str(path.relative_to(ROOT))}
    except Exception as e:
        signal.alarm(0);return{'pair':[i,j],'status':'NO_CUBIC_TRACE','seconds':time.monotonic()-start,'error':str(e)}
def run():
    global ENGINE,OUTPUT
    start=time.monotonic();scratch=ROOT/'work/first_I_Q3_cubic_S_matrix';OUTPUT=scratch/'columns';OUTPUT.mkdir(parents=True,exist_ok=True);assert not(scratch/'stage_report.json').exists(),'do not repeat unchanged cubic S stage';spec=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json');candidate=archive(spec['archive_sources'][4]['archive']);ENGINE=Division(candidate);base.initialize(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'],screen=True);ENGINE.G=[{m:VF.from_old(c)for m,c in g.items()}for g in ENGINE.G[:37]];jobs=[]
    for i in range(15):
        for j in range(i):
            lc=tuple(max(a,b)for a,b in zip(ENGINE.LM[i],ENGINE.LM[j]))
            if sum(lc)==3:jobs.append((i,j))
    assert len(jobs)==50;print('CUBIC_S_TRACE_BATCH_READY',len(jobs),'workers4','per_pair30','stage600','seconds',time.monotonic()-start,flush=True);records=[];pool=mp.get_context('fork').Pool(4)
    try:
        for r in pool.imap_unordered(worker,jobs,chunksize=1):records.append(r);print('CUBIC_S_TRACE_RESULT',json.dumps(r),'stage_seconds',time.monotonic()-start,flush=True);assert time.monotonic()-start<600
        pool.close();pool.join()
    except BaseException:pool.terminate();pool.join();raise
    report={'status':'ALL50_EXACT_CUBIC_S_TRACES_MATRIX_REQUIRES_RANK_PROOF'if all(r['status']=='EXACT_CUBIC_S_POSITIVE_TRACE'for r in records)else'PARTIAL_CUBIC_S_TRACES_NO_RANK_THEOREM','records':sorted(records,key=lambda r:r['pair']),'basis_source_sha256':hashlib.sha256((ROOT/spec['archive_sources'][4]['archive']).read_bytes()).hexdigest(),'fixed_factor_polynomials':[r['polynomial']for r in archive('research_inputs/first_I_A0_scalar_factors.json')['factors']],'limits':{'workers':4,'per_pair_seconds':30,'stage_seconds':600,'per_pair_bytes':64*1024*1024}};(scratch/'stage_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
