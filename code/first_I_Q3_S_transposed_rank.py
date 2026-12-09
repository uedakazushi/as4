#!/usr/bin/env python3
"""Positive column combinations in the22-row cubic S matrix,via transpose."""
import json,signal,time
from first_I_uniform_cubic_rank import ROOT,PC,Units,generate,eliminate
from first_I_reflected_regular_points import archive
from exact_parameter_fraction import RF
from flint import fmpz_mpoly

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q3_S_transposed_rank';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped transposed cubic rank stage'
    def expired(a,b):raise TimeoutError('600-second transposed cubic-rank stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);data=json.loads((ROOT/'work/first_I_Q3_S_matrix_rank/report.json').read_text());M=[[fmpz_mpoly(s,PC)for s in row]for row in data['integer_polynomial_matrix']];active=data['active_source_columns'];rows=[{i:RF(M[i][j])for i in range(22)if M[i][j]}for j in active];units=Units(generate(scratch/'units')['S21_factors']+archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz')['fixed_factor_polynomials']);history=[];deadline=time.monotonic()+300;counter=[0];failure=None
    while len(history)<22:
        backup=[dict(row)for row in rows];remaining=deadline-time.monotonic()
        if remaining<=0:failure='300-second transposed rank cap';break
        try:batch=eliminate(rows,22,1,units,budget=remaining,scratch=scratch/'column_ideals',call_counter=counter)
        except(AssertionError,TimeoutError)as e:rows=backup;failure=str(e);break
        history.extend(batch);print('TRANSPOSED_CUBIC_S_UNIT_PREFIX',len(history),'column_ideal_calls',counter[0],'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'EXACT_TRANSPOSED_CUBIC_S_RANK22_REQUIRES_SOURCE_ADOPTION'if len(history)==22 else'PARTIAL_TRANSPOSED_CUBIC_S_RANK','rank_lower':len(history),'unit_prefix_history':history,'active_source_columns':active,'remaining_rows':[{'row':i,'coefficients':{str(j):c.encode()for j,c in row.items()}}for i,row in enumerate(rows)if row],'column_ideal_calls':counter[0],'stopped_reason':failure,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'rank',len(history),'reason',failure,'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
