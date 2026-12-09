#!/usr/bin/env python3
"""Cubic S rank ON one reflected curve,with reduced unit-product targets.

Curve-equation rows specialize to zero. The completed global6-prefix is
replayed,then new positive certificates use the actual curve hypothesis.
Limits:300s,12 scalar ideals,30s per ideal,24 entries per ideal.
"""
import argparse,json,math,os,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly
from first_I_uniform_cubic_rank import ROOT,PC,Units,generate,eliminate
from first_I_reflected_regular_points import archive
from first_I_Q3_S_polynomial_input import build
from exact_parameter_fraction import RF,ZERO

def proposal(rows,forced,units,scratch,counter,deadline):
    columns={}
    for i,row in enumerate(rows):
        if i in forced.values():continue
        for j,c in row.items():part,res=units.strip(c.num);columns.setdefault(j,[]).append((len(res),i,part,c.den,res))
    for col,entries in sorted(columns.items(),key=lambda p:sum(v[0]for v in p[1])):
        remaining=deadline-time.monotonic();assert remaining>0 and counter[0]<12,'finite curve-unit-product gate';counter[0]+=1;unique=[];seen=set()
        for e in sorted(entries,key=lambda e:e[0]):
            if str(e[-1])in seen:continue
            seen.add(str(e[-1]));unique.append(e)
            if len(unique)==23:break
        ri=forced[col];c=rows[ri][col];part,res=units.strip(c.num);unique.append((len(res),ri,part,c.den,res));folder=scratch/f'call{counter[0]}';folder.mkdir(parents=True,exist_ok=True);out=folder/'weights.txt';assert not out.exists()
        text='ring R=0,(k,tau),dp;short=0;\nideal I='+','.join('('+str(e[-1])+')'for e in unique)+';ideal G=std(I);\nideal A=1,'+','.join('('+str(f)+')'for f in units.atoms)+';poly target=0;int j;for(j=1;j<=size(A);j++){if(reduce(A[j],G)==0){target=A[j];break;}}\nif(target==0){poly rr=1;intvec ee;int pass;int hit=0;for(pass=1;pass<=3;pass++){for(j=2;j<=size(A);j++){rr=reduce(rr*A[j],G);ee[j]=ee[j]+1;if(rr==0){hit=1;break;}}if(hit==1){break;}}if(hit==1){target=1;for(j=2;j<=size(A);j++){target=target*A[j]^ee[j];}}}\nif(target==0){print("NO_UNIT_PRODUCT_WITHIN_THREE_PASSES");quit;}\nmatrix W=lift(I,ideal(target));matrix AA[1][size(I)]=I;matrix err=AA*W-matrix(ideal(target));if(size(ideal(err))!=0){print("FAILED_CURVE_UNIT_IDENTITY");quit;}\nlink out=":w '+str(out)+'";write(out,string(target));write(out,string(nrows(W)));for(j=1;j<=nrows(W);j++){write(out,string(W[j,1]));}close(out);print("POSITIVE_CURVE_UNIT_PRODUCT");quit;\n';script=folder/'input.sing';script.write_text(text);env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
        try:p=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(script)],capture_output=True,text=True,timeout=min(30,remaining),env=env);(folder/'output.txt').write_text(p.stdout+p.stderr)
        except subprocess.TimeoutExpired:print('CURVE_UNIT_IDEAL_TIMEOUT',col,'call',counter[0],flush=True);continue
        if p.returncode or not out.exists():continue
        assert out.stat().st_size<=64*1024*1024;lines=out.read_text().splitlines();assert int(lines[1])==len(unique)and len(lines)==len(unique)+2;qc=fmpq_mpoly_ctx.get(('k','tau'))
        def scalar(s):
            q=fmpq_mpoly(s,qc);D=math.lcm(*(int(c.denominator)for c in q.to_dict().values()))if q else 1;return RF(PC.from_dict({e:int(c*D)for e,c in q.to_dict().items()}),PC.constant(D))
        target=scalar(lines[0]);assert units.test(target.num)is not None and units.test(target.den)is not None;new={};ids=[];co=[]
        for e,line in zip(unique,lines[2:]):
            _,ri,part,den,res=e;c=scalar(line)*RF(den,part)
            if not c:continue
            assert units.test(c.den)is not None;ids.append(ri);co.append(c.encode())
            for j,v in rows[ri].items():new[j]=new.get(j,ZERO)+c*v
        new={j:c for j,c in new.items()if c};assert new.get(col,ZERO)==target
        return new,{'source_rows':ids,'coefficients':co,'pivot_column':col,'curve_reduced_unit_product_target':lines[0]}
    return None
def run(curve):
    start=time.monotonic();scratch=ROOT/f'work/first_I_Q3_curve_unit_rank_F{curve}';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped curve-rank stage'
    def expired(a,b):raise TimeoutError('600-second curve S-matrix rank stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz');M,scaling=build(inp);active=[j for j in range(50)if any(M[i][j]for i in range(22))];rows=[{i:RF(M[i][j])for i in range(22)if M[i][j]}for j in active];units=Units(generate(scratch/'units')['S21_factors']+inp['fixed_factor_polynomials']);prefix=archive('research_inputs/first_I_Q3_rank_attempts_discovery.json.gz')['records']['transposed_S_rank']['unit_prefix_history'];assert len(prefix)==6;assert eliminate(rows,22,6,units,budget=120,expected=prefix)==prefix
    F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],PC);dk=int(F.degrees()[0]);F=PC.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});assert units.test(F)is None;events=[];count=6;counter=[0];deadline=time.monotonic()+300;zero_rows=[];failure=None
    while count<22:
        backup=[dict(row)for row in rows];remaining=deadline-time.monotonic()
        if remaining<=0:failure='300-second conditional curve rank cap';break
        try:batch=eliminate(rows,22,1,units,budget=remaining,scratch=None)
        except AssertionError as e:
            rows=backup
            if 'no unit or supported Bezout row'not in str(e):failure=str(e);break
            if zero_rows:
                for ri in zero_rows:
                    for c in rows[ri].values():assert not c.num%F
                    rows[ri]={}
                events.append({'kind':'discard_curve_zero_rows','rows':zero_rows});zero_rows=[]
            forced={}
            for j in sorted(set(j for row in rows for j in row)):ri=len(rows);rows.append({j:RF(F)});forced[j]=ri;zero_rows.append(ri)
            events.append({'kind':'add_curve_zero_rows','rows':[[ri,j]for j,ri in forced.items()]})
            try:added=proposal(rows,forced,units,scratch/'column_ideals',counter,deadline)
            except(AssertionError,TimeoutError)as e:failure=str(e);break
            if added is None:failure='no bounded reduced unit-product certificate';break
            new,comb=added;i=len(rows);rows.append(new)
            try:batch=eliminate(rows,22,1,units,budget=max(0.001,deadline-time.monotonic()),scratch=None)
            except(AssertionError,TimeoutError)as e:failure=str(e);break
            assert batch[0]['row']==i;comb['pivot_column']=batch[0]['column'];batch[0]['row_combination']=comb
        events.append({'kind':'positive_unit_pivot','record':batch[0]});count+=1;print('CURVE_CUBIC_S_UNIT_RANK',curve,count,'calls',counter[0],'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'EXACT_REFLECTED_CURVE_CUBIC_S_RANK22_REQUIRES_ADOPTION'if count==22 else'PARTIAL_REFLECTED_CURVE_CUBIC_S_RANK','curve':curve,'reflected_curve_polynomial':str(F),'rank_lower':count,'global_positive_prefix':prefix,'conditional_events':events,'active_source_columns':active,'unit_scaling_recipe':scaling,'column_ideal_calls':counter[0],'stopped_reason':failure,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],curve,count,'reason',failure,'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--curve',type=int,choices=[15,38],required=True);run(p.parse_args().curve)
