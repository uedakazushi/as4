#!/usr/bin/env python3
"""Unit row/column preconditioning and bounded rank of the22-row S matrix."""
import json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_uniform_cubic_rank import PC,Units,generate,eliminate
from exact_parameter_fraction import RF

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q3_S_matrix_rank';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped S-matrix rank stage'
    def expired(a,b):raise TimeoutError('600-second cubic S-matrix rank stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz');ctx=fmpq_mpoly_ctx.get(('k','tau'));factors=[fmpq_mpoly(s,ctx)for s in inp['fixed_factor_polynomials']];nc=len(inp['columns']);raw=[[col['cubic_coefficients'][i]for col in inp['columns']]for i in range(22)];cores=[[fmpq_mpoly(r['factor_free_rational_coefficient_core'],ctx)for r in row]for row in raw];v=[[r['signed_fixed_factor_valuations']for r in row]for row in raw];rowshift=[[min(v[i][j][h]for j in range(nc)if cores[i][j])for h in range(19)]for i in range(22)];colshift=[[min((v[i][j][h]-rowshift[i][h]for i in range(22)if cores[i][j]),default=0)for h in range(19)]for j in range(nc)];polys=[];rowconstants=[];maxexp=0
    for i in range(22):
        row=[]
        for j in range(nc):
            p=cores[i][j]
            if p:
                for h,f in enumerate(factors):e=v[i][j][h]-rowshift[i][h]-colshift[j][h];assert 0<=e<=128;maxexp=max(maxexp,e);p*=f**e
            row.append(p)
        den=math.lcm(*(int(c.denominator)for p in row for c in p.to_dict().values()));rowconstants.append(den);polys.append([PC.from_dict({e:int(c*den)for e,c in p.to_dict().items()})for p in row])
    nonzero=[j for j in range(nc)if any(polys[i][j]for i in range(22))];rows=[{j:RF(polys[i][old])for j,old in enumerate(nonzero)if polys[i][old]}for i in range(22)];texts=generate(scratch/'units')['S21_factors']+inp['fixed_factor_polynomials'];units=Units(texts);history=[];deadline=time.monotonic()+300;failure=None
    print('CUBIC_S_POLYNOMIAL_RANK_INPUT',22,len(nonzero),'maxfactorpower',maxexp,'cells',sum(map(len,rows)),'seconds',time.monotonic()-start,flush=True)
    while len(history)<22:
        backup=[dict(row)for row in rows];remaining=deadline-time.monotonic()
        if remaining<=0:failure='300-second S-matrix unit rank cap';break
        try:batch=eliminate(rows,len(nonzero),1,units,budget=remaining,scratch=None)
        except(AssertionError,TimeoutError)as e:rows=backup;failure=str(e);break
        history.extend(batch);print('CUBIC_S_UNIT_RANK_PREFIX',len(history),'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'EXACT_CUBIC_S_MATRIX_UNIT_RANK22_REQUIRES_SOURCE_ADOPTION'if len(history)==22 else'PARTIAL_CUBIC_S_MATRIX_UNIT_RANK','rank_lower':len(history),'row_factor_shifts':rowshift,'column_factor_shifts':colshift,'row_integer_scales':rowconstants,'active_source_columns':nonzero,'integer_polynomial_matrix':[[str(p)for p in row]for row in polys],'unit_prefix_history':history,'remaining_rows':[{'row':i,'coefficients':{str(j):c.encode()for j,c in row.items()}}for i,row in enumerate(rows)if row],'stopped_reason':failure,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'rank',len(history),'reason',failure,'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
