#!/usr/bin/env python3
"""Finite numeric-process batch of exact fixed-frame quotient columns.

Four arithmetic worker processes;180s per column,1800s whole stage.
These remainders are discovery inputs, not extra-Pf membership certificates.
Completed extra0 is reused by source hash, not recomputed or time-extended.
"""
import hashlib,json,multiprocessing as mp,signal,time
from pathlib import Path
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_double_cubic_generic_exclusion import Division
from first_I_other_curves_rank_bound import extra_pfaffians,raw_pfaffians
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF,STATS

ENGINE=None;TEXTS={};OUTPUT=None

def worker(job):
    start=time.monotonic();kind,index=job;text=TEXTS[kind][index];path=OUTPUT/f'{kind}_{index:02d}.json'
    def expired(signum,frame):raise TimeoutError('180-second quotient-column budget')
    signal.signal(signal.SIGALRM,expired);signal.alarm(180)
    try:
        f={m:VF.from_old(c)for m,c in ENGINE.parse(text).items()};zero=VF();steps=0
        while f:
            if time.monotonic()-start>=180:raise TimeoutError('180-second quotient-column budget')
            options=[m for m in f if m in ENGINE.reducers]
            if not options:break
            m=max(options,key=ENGINE.key);j,shift=ENGINE.reducers[m];c=f.pop(m)
            for mm,co in ENGINE.G[j].items():
                if mm==ENGINE.LM[j]:continue
                at=ENGINE.add(mm,shift);v=f.get(at,zero)-c*co
                if v:f[at]=v
                else:f.pop(at,None)
            steps+=1
        assert all(m not in ENGINE.reducers for m in f)
        r={'status':'EXACT_FIXED_TRIANGULAR_SUBSPACE_REMAINDER_DISCOVERY_ONLY','source_kind':kind,'source_index':index,
           'source_text_sha256':hashlib.sha256(text.encode()).hexdigest(),'monomials':len(f),
           'remainder':[[m,c.encode()]for m,c in sorted(f.items())],
           'limits':['No whole-Q ideal nonmembership inferred.','All remaining rows must be checked after solving for source coefficients.']}
        encoded=(json.dumps(r,indent=2)+'\n').encode();assert len(encoded)<=64*1024*1024,'64MiB per-column output gate';assert time.monotonic()-start<180
        path.write_bytes(encoded);signal.alarm(0)
        return {'kind':kind,'index':index,'status':'EXACT_QUOTIENT_COMPLETE_NOT_MEMBERSHIP','steps':steps,'monomials':len(f),'bytes':len(encoded),'seconds':time.monotonic()-start,'file':str(path.relative_to(ROOT))}
    except Exception as e:
        signal.alarm(0)
        if path.exists():path.unlink()
        return {'kind':kind,'index':index,'status':'NO_COMPLETED_QUOTIENT','seconds':time.monotonic()-start,'error':str(e)}

def run():
    global ENGINE,TEXTS,OUTPUT
    start=time.monotonic();scratch=ROOT/'work/first_I_Pf_quotient_columns_vf';OUTPUT=scratch/'columns';OUTPUT.mkdir(parents=True,exist_ok=True);assert not(scratch/'stage_report.json').exists(),'do not restart unchanged completed/stopped stage'
    spec=prepare(scratch/'raw');ENGINE=Division(archive(spec['archive_sources'][4]['archive']));base.initialize(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'],screen=True);ENGINE.G=[{m:VF.from_old(c)for m,c in g.items()}for g in ENGINE.G];TEXTS={'old':raw_pfaffians(scratch/'raw'),'extra':extra_pfaffians(scratch/'raw')};assert len(TEXTS['old'])==33 and len(TEXTS['extra'])==2
    prior=ROOT/'work/first_I_extra_pf_quotient_0_factored_screen_valuations/quotient_remainder.json';r=json.loads(prior.read_text());assert r['source_text_sha256']==hashlib.sha256(TEXTS['extra'][0].encode()).hexdigest()and r['factored_parameter_arithmetic']['signed_valuations'];assert r['status']=='EXACT_FIXED_TRIANGULAR_SUBSPACE_REMAINDER_DISCOVERY_ONLY';(OUTPUT/'extra_00.json').write_bytes(prior.read_bytes())
    jobs=[('old',i)for i in range(33)]+[('extra',1)];records=[];print('BOUNDED_QUOTIENT_BATCH_READY',len(jobs),'workers4','per_column180','stage1800','seconds',time.monotonic()-start,flush=True)
    pool=mp.get_context('fork').Pool(processes=4)
    try:
        for result in pool.imap_unordered(worker,jobs,chunksize=1):
            records.append(result);print('QUOTIENT_COLUMN_RESULT',json.dumps(result),'stage_seconds',time.monotonic()-start,flush=True)
            assert time.monotonic()-start<1800,'whole quotient stage1800-second gate'
        pool.close();pool.join()
    except BaseException:
        pool.terminate();pool.join();raise
    report={'status':'ALL35_FIXED_FRAME_QUOTIENTS_DISCOVERY_ONLY'if all(r['status']=='EXACT_QUOTIENT_COMPLETE_NOT_MEMBERSHIP'for r in records)else'PARTIAL_QUOTIENT_COLUMNS_NOT_MEMBERSHIP',
            'new_jobs':records,'reused_extra0_source_sha256':r['source_text_sha256'],'source_binary_sha256':spec['fresh_source_sha256'],
            'limits':{'workers':4,'per_column_seconds':180,'whole_stage_seconds':1800,'per_column_bytes':64*1024*1024},
            'warning':'Even all35 exact remainders do not prove extra-Pf membership before solving33 coefficients and checking all62 rows.'}
    (scratch/'stage_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True)

if __name__=='__main__':run()
