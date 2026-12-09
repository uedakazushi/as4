#!/usr/bin/env python3
"""New tau24 method: positive truncated GB of quadrics ONLY.

Unlike the stopped whole Q/Pf/target std and sparse495 solve, first compute
degree3 from15 quadrics (30s),then degree4 from that completed basis (60s).
Every exported change-of-basis coefficient is independently replayed over
QQ(k). Completed stages are retained; no unchanged retry after a stop.
"""
import hashlib, json, math, os, subprocess, time
from flint import fmpq_mpoly_ctx, fmpq_mpoly
from first_I_reflected_regular_points import ROOT, archive, prepare
from exact_parameter_fraction import RF, PC, ZERO


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_tau24_quadric_truncation_checked_coefficients';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped stage'
    spec=prepare(scratch/'raw');model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text())
    source=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
    qc=fmpq_mpoly_ctx.get(('k','tau'));priority=[7,1,5,8,6,2,4,0,3]
    def num(q):
        D=math.lcm(*(int(c.denominator)for c in q.coeffs()))if q else 1
        return PC.from_dict({e:int(c*D)for e,c in q.to_dict().items()}),D
    def coefficient(n,d):
        a,A=num(fmpq_mpoly(n,qc));b,B=num(fmpq_mpoly(d,qc));return RF(a*B,b*A)
    def specialize(text):
        dd={}
        for e,c in fmpq_mpoly(text,source).to_dict().items():
            m=e[:9];q=qc.from_dict({(e[9],0):c*24**e[10]});a,D=num(q)
            dd[m]=dd.get(m,ZERO)+RF(a,PC.constant(D))
        return {m:c for m,c in dd.items()if c}
    original=[specialize(s)for s in model['quadrics']]
    def encode(poly):
        terms=[]
        for m,c in poly.items():
            mon='*'.join('w'+str(i)+('^'+str(e)if e!=1 else '')for i,e in enumerate(m)if e)
            scalar='number('+str(c.num)+')/number('+str(c.den)+')'
            terms.append('('+scalar+')'+('*'+mon if mon else ''))
        return '+'.join(terms)or'0'
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'
    env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    current=original;records=[]
    def decode_one(lines,pos):
        n=int(lines[pos]);pos+=1;answer={}
        for h in range(n):
            exp=list(map(int,lines[pos].split(',')));pos+=1;assert len(exp)==9
            m=[0]*9
            for i,e in zip(priority,exp):m[i]=e
            a,b=lines[pos:pos+2];pos+=2;c=coefficient(a,b)
            assert c and c.complexity()<=65536,'finite rational coefficient complexity'
            assert tuple(m)not in answer;answer[tuple(m)]=c
        return answer,pos
    try:
        for bound,budget in[(3,30),(4,60)]:
            folder=scratch/('degree'+str(bound));folder.mkdir(exist_ok=True);out=folder/'coefficients.txt'
            script='ring R=(0,k),('+','.join('w'+str(i)for i in priority)+'),dp;short=0;\n'
            script+='ideal I='+','.join('('+encode(q)+')'for q in current)+';\n'
            script+='poly pp;number nn;int i;int j;int h;int termcount=0;\n'
            export='write(out,string(size(pp)));while(pp!=0){termcount++;if(termcount>300000){print("TERM_CAP300000");quit;}write(out,string(leadexp(pp)));nn=leadcoef(pp);write(out,string(numerator(nn)));write(out,string(denominator(nn)));pp=pp-lead(pp);}\n'
            check=folder/'input_roundtrip.txt'
            script+='link check=":w '+str(check)+'";write(check,string(size(I)));for(i=1;i<=size(I);i++){pp=I[i];'+export.replace('write(out,','write(check,')+'}close(check);print("INPUT_ROUNDTRIP_EXPORTED");\n'
            script+='degBound='+str(bound)+';matrix C;ideal G=liftstd(I,C);\n'
            script+='matrix II[1][size(I)]=I;matrix GG[1][size(G)]=G;matrix err=II*C-GG;if(size(ideal(err))!=0){print("FAILED_STAGE_IDENTITY");quit;}\n'
            script+='link out=":w '+str(out)+'";write(out,"BASIS");write(out,string(size(G)));\n'
            script+='for(i=1;i<=size(G);i++){pp=G[i];'+export+'}\n'
            script+='write(out,"MATRIX");write(out,string(nrows(C)));write(out,string(ncols(C)));for(i=1;i<=nrows(C);i++){for(j=1;j<=ncols(C);j++){if(C[i,j]!=0){write(out,string(i)+","+string(j));pp=C[i,j];'+export+'}}}write(out,"END");close(out);print("POSITIVE_TRUNCATION_EXPORTED");quit;\n'
            path=folder/'input.sing';path.write_text(script)
            print('TAU24_QUADRICS_ONLY_BEGIN','degree',bound,'source_count',len(current),'budget',budget,
                  'input_bytes',len(script),'seconds',time.monotonic()-start,flush=True)
            def input_roundtrip():
                lines=check.read_text().splitlines();pos=1;assert int(lines[0])==len(current)
                for q in current:
                    actual,pos=decode_one(lines,pos)
                    assert actual==q,'CAS input coefficient roundtrip failed'
                assert pos==len(lines)
                print('PASS_TAU24_CAS_INPUT_ROUNDTRIP',bound,len(current),flush=True)
            try:
                process=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],
                                       env=env,capture_output=True,text=True,timeout=budget)
            except subprocess.TimeoutExpired as e:
                text=(e.stdout or b'').decode()if isinstance(e.stdout,bytes)else e.stdout or''
                (folder/'output.txt').write_text(text)
                input_roundtrip()
                raise TimeoutError('quadrics-only degree'+str(bound)+' budget'+str(budget))
            (folder/'output.txt').write_text(process.stdout+process.stderr)
            input_roundtrip()
            assert process.returncode==0 and 'POSITIVE_TRUNCATION_EXPORTED'in process.stdout and '?'not in process.stdout
            lines=out.read_text().splitlines();pos=0
            def readpoly():
                nonlocal pos
                answer,pos=decode_one(lines,pos)
                return answer
            assert lines[pos]=='BASIS';pos+=1;n=int(lines[pos]);pos+=1
            assert n<=100,'truncated basis100 cap';G=[readpoly()for j in range(n)]
            assert lines[pos]=='MATRIX';pos+=1;nr,nc=map(int,lines[pos:pos+2]);pos+=2;assert nr==len(current)and nc==n
            changes=[];reconstructed=[{}for j in G]
            while lines[pos]!='END':
                i,j=map(int,lines[pos].split(','));pos+=1;i-=1;j-=1;q=readpoly();changes.append([i,j,{str(m):c.encode()for m,c in q.items()}])
                for m,a in current[i].items():
                    for shift,b in q.items():
                        mon=tuple(x+y for x,y in zip(m,shift));reconstructed[j][mon]=reconstructed[j].get(mon,ZERO)+a*b
            pos+=1;assert pos==len(lines)
            for j,(actual,expected)in enumerate(zip(reconstructed,G)):
                mons=set(actual)|set(expected)
                assert all(actual.get(m,ZERO)==expected.get(m,ZERO)for m in mons),('fresh positive coefficient replay',bound,j)
                assert all(sum(m)<=bound for m in expected)
            record={'degree_bound':bound,'basis_count':len(G),'degree_distribution':{str(d):sum(sum(next(iter(q)))==d for q in G)for d in range(2,bound+1)},
                    'positive_changes':changes,'basis':[{str(m):c.encode()for m,c in q.items()}for q in G],
                    'all_positive_polynomial_coefficients_fresh':True,'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
            records.append(record);(folder/'verified.json').write_text(json.dumps(record,indent=2)+'\n')
            print('PASS_TAU24_QUADRICS_ONLY_POSITIVE',record['degree_distribution'],'seconds',time.monotonic()-start,flush=True)
            current=G
    except BaseException as e:
        report={'status':'BOUNDED_QUADRICS_ONLY_TRUNCATION_STOP','error':repr(e),'completed_stages':records,'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],str(e),'seconds',report['seconds'],flush=True);return report
    report={'status':'POSITIVE_TAU24_QUADRICS_ONLY_DEGREE4_TRUNCATION_ALL_ROWS','records':records,
            'fresh_original_source_sha256':spec['fresh_source_sha256'],'seconds':time.monotonic()-start,
            'limits':['No original PA0 membership or generic AS exclusion is yet proved.','Next reduce the35 Pfaffians andPA0 to the small degree4 standard space.']}
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
