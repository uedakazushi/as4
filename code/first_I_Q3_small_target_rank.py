#!/usr/bin/env python3
"""Cubic S rank using small positive unit targets,without a huge U^3 input.

The old300s/12call/30s/24entry bounds are retained. Each proposed row is
multiplied in QQ(k,tau) and every denominator is checked before use.
"""
import json,math,os,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_uniform_cubic_rank import ROOT,PC,Units,generate,eliminate
from first_I_reflected_regular_points import archive
from first_I_Q3_S_polynomial_input import build
from exact_parameter_fraction import RF,ZERO

def propose(rows,units,scratch,counter,deadline):
    columns={}
    for i,row in enumerate(rows):
        for j,c in row.items():part,residual=units.strip(c.num);columns.setdefault(j,[]).append((len(residual),i,part,c.den,residual))
    for col,entries in sorted(columns.items(),key=lambda z:sum(v[0]for v in z[1])):
        remaining=deadline-time.monotonic();assert remaining>0 and counter[0]<12,'finite small-target column gate';counter[0]+=1;unique=[];seen=set()
        for e in sorted(entries,key=lambda e:e[0]):
            if str(e[-1])in seen:continue
            seen.add(str(e[-1]));unique.append(e)
            if len(unique)==24:break
        folder=scratch/f'call{counter[0]}';folder.mkdir(parents=True,exist_ok=True);output=folder/'weights.txt';assert not output.exists();small=PC.constant(1)
        for f in units.atoms:
            if sum(f.degrees())<=2:small*=f
        # Native powers are formed only after the constant and single-atom
        # tests. No full product of the large G24/F38 factors is parsed.
        text='ring R=0,(k,tau),dp;short=0;\nideal I='+','.join('('+str(e[-1])+')'for e in unique)+';ideal G=std(I);\nideal T=1,'+','.join('('+str(f)+')'for f in units.atoms)+';int hit=0;int j;for(j=1;j<=size(T);j++){if(reduce(T[j],G)==0){hit=j;break;}}\nif(hit==0){poly UU='+str(small)+';T=UU,UU^2;for(j=1;j<=size(T);j++){if(reduce(T[j],G)==0){hit=j;break;}}}\nif(hit==0){print("NO_SMALL_UNIT_TARGET");quit;}\nmatrix W=lift(I,ideal(T[hit]));matrix AA[1][size(I)]=I;matrix err=AA*W-matrix(ideal(T[hit]));if(size(ideal(err))!=0){print("FAILED_POSITIVE_UNIT_ROW");quit;}\nlink out=":w '+str(output)+'";write(out,string(T[hit]));write(out,string(nrows(W)));for(j=1;j<=nrows(W);j++){write(out,string(W[j,1]));}close(out);print("EXACT_SMALL_TARGET_UNIT_ROW");quit;\n';script=folder/'input.sing';script.write_text(text);env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
        try:p=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(script)],capture_output=True,text=True,timeout=min(30,remaining),env=env);(folder/'output.txt').write_text(p.stdout+p.stderr)
        except subprocess.TimeoutExpired:print('SMALL_TARGET_COLUMN_TIMEOUT',col,'call',counter[0],flush=True);continue
        if p.returncode or not output.exists():continue
        lines=output.read_text().splitlines();n=int(lines[1]);assert n==len(unique)and len(lines)==n+2;qc=fmpq_mpoly_ctx.get(('k','tau'))
        def scalar(s):
            f=fmpq_mpoly(s,qc);D=math.lcm(*(int(c.denominator)for c in f.to_dict().values()))if f else 1;return RF(PC.from_dict({e:int(c*D)for e,c in f.to_dict().items()}),PC.constant(D))
        target=scalar(lines[0]);assert units.test(target.num)is not None and units.test(target.den)is not None;new={};ids=[];coeff=[]
        for e,line in zip(unique,lines[2:]):
            _,ri,part,den,residual=e;c=scalar(line)*RF(den,part)
            if not c:continue
            assert units.test(c.den)is not None;ids.append(ri);coeff.append(c.encode())
            for j,v in rows[ri].items():w=new.get(j,ZERO)+c*v;new[j]=w
        new={j:c for j,c in new.items()if c};assert new.get(col,ZERO)==target;return new,{'source_rows':ids,'coefficients':coeff,'pivot_column':col,'small_target':lines[0]}
    return None
def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q3_small_target_rank';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped small-target rank';inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz');M,recipe=build(inp);active=[j for j in range(50)if any(M[i][j]for i in range(22))];rows=[{i:RF(M[i][j])for i in range(22)if M[i][j]}for j in active];units=Units(generate(scratch/'units')['S21_factors']+inp['fixed_factor_polynomials']);history=[];counter=[0];deadline=time.monotonic()+300;failure=None
    while len(history)<22:
        backup=[dict(row)for row in rows];remaining=deadline-time.monotonic()
        if remaining<=0:failure='300-second small-target rank cap';break
        try:batch=eliminate(rows,22,1,units,budget=remaining,scratch=None)
        except AssertionError as e:
            rows=backup
            if 'no unit or supported Bezout row'not in str(e):failure=str(e);break
            try:added=propose(rows,units,scratch/'column_ideals',counter,deadline)
            except(AssertionError,TimeoutError)as e:failure=str(e);break
            if added is None:failure='no positive small unit target';break
            new,combination=added;i=len(rows);rows.append(new)
            try:batch=eliminate(rows,22,1,units,budget=max(0.001,deadline-time.monotonic()),scratch=None)
            except(AssertionError,TimeoutError)as e:rows=backup;failure=str(e);break
            assert batch[0]['row']==i;combination['pivot_column']=batch[0]['column'];batch[0]['row_combination']=combination
        history.extend(batch);print('Q3_SMALL_TARGET_UNIT_PREFIX',len(history),'calls',counter[0],'seconds',time.monotonic()-start,flush=True)
    report={'status':'EXACT_CUBIC_S_UNIT_RANK22_REQUIRES_ADOPTION'if len(history)==22 else'PARTIAL_SMALL_TARGET_CUBIC_S_RANK','rank_lower':len(history),'unit_prefix_history':history,'active_source_columns':active,'scaling_recipe':recipe,'column_ideal_calls':counter[0],'stopped_reason':failure,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'rank',len(history),'reason',failure,'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
