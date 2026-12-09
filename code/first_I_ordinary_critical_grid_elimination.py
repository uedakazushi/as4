#!/usr/bin/env python3
"""Bounded exact elimination only on the8 ordinary positive-frame rows.
No field reconstruction or AS conclusion is made by this discovery driver.
"""
import json,signal,time
from first_I_E_pair_intersection import build
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();work=ROOT/'work/first_I_ordinary_critical_grid_elimination';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();r={'status':'ELIMINATION_ONLY_WIP','records':[]}
    def expired(a,b):raise TimeoutError('600-second ordinary-critical elimination')
    try:
        for i in range(3,11):
            for j in range(14):
                assert time.monotonic()-start<600
                q=build(i,j);signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))));r['records'].append(q)
            (work/'progress.json').write_text(json.dumps(r,indent=2)+'\n')
        r['status']='ALL112_ORDINARY_CRITICAL_RESULTANTS_ONLY';print(r['status'],'seconds',time.monotonic()-start,flush=True);return r
    except BaseException as ex:r.update(status='BOUNDED_ORDINARY_CRITICAL_ELIMINATION_STOP',error=str(ex));raise
    finally:signal.alarm(0);r['seconds']=time.monotonic()-start;(work/'report.json').write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':run()
