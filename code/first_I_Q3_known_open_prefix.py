#!/usr/bin/env python3
"""Bounded cubic unit-prefix on the open avoiding already AS-excluded poles.

No new AS exclusion is inferred. Only completed five-pivot blocks are
saved;stopped final blocks are rolled back to their last positive trace.
"""
import json,signal,time
from first_I_uniform_cubic_rank import ROOT,Units,source,matrix,generate,eliminate
from first_I_reflected_regular_points import archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q3_known_open_prefix';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped cubic-prefix stage'
    def expired(a,b):raise TimeoutError('600-second cubic-prefix stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);q=source(scratch/'raw');S21=generate(scratch/'units')['S21_factors'];additional=[r['polynomial']for r in archive('research_inputs/first_I_A0_scalar_factors.json')['factors']];units=Units(S21+additional);rows,ncols=matrix(q,3);assert len(rows)==165 and ncols==135;history=[];deadline=time.monotonic()+300;failure=None
    while len(history)<115:
        backup=[dict(row)for row in rows];remaining=deadline-time.monotonic()
        if remaining<=0:failure='300-second total cubic-prefix cap';break
        try:batch=eliminate(rows,ncols,5,units,budget=remaining,scratch=None)
        except(AssertionError,TimeoutError)as e:rows=backup;failure=str(e);break
        history.extend(batch);print('Q3_COMPLETED_POSITIVE_PREFIX',len(history),'cells',sum(map(len,rows)),'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'EXACT_COMPLETED_CUBIC_UNIT_PREFIX_NOT_FULL_RANK_THEOREM','coefficient_ring':'S21 and all19 alreadyAS-excluded A0 scalar factors inverted','extra_unit_factors':additional,'unit_prefix_history':history,'rank_lower':len(history),'target_rank':117,'remaining_columns':sorted(set(j for row in rows for j in row)),'remaining_rows':[{'row':i,'coefficients':{str(j):c.encode()for j,c in row.items()}}for i,row in enumerate(rows)if row],'stopped_reason':failure,'seconds':time.monotonic()-start,'limits':['The source135-column cubic matrix has generic rank117;this stage supplies a lower bound on the stated open only.','The extra factors must be matched with their existing all-closed AS exclusion theorems before classification use.']};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'rank_lower',len(history),'reason',failure,'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
