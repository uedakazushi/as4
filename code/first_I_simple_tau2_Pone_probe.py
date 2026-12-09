#!/usr/bin/env python3
"""Normalize the homogeneous nonzero Pfaffian to1 by top scaling.

Over the algebraically closed characteristic-zero base,this covers all
Punit candidates via a cube root. No inverse variable or v11 normalization.
30s,degree8,100000terms,2GiB,64MiB;only full positive units are exclusions.
"""
import json,os,resource,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();work=ROOT/'work/first_I_simple_tau2_Pone';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    old=json.loads((ROOT/'work/first_I_simple_tau2_homogeneous_power/report.json').read_text());order=[4,0,1,2,3,5,6,7,8,9];names=tuple('u'+str(j)for j in order);ctx=fmpq_mpoly_ctx.get(names)
    I=[fmpq_mpoly(q,ctx)for q in old['original_inputs']];P=fmpq_mpoly(old['targets'][0],ctx);I.append(P-ctx.constant(1))
    script='ring R=0,('+','.join(names)+'),dp;short=0;ideal I='+','.join(map(str,I))+';int i;int j;int h;int chosen=0;int count=0;for(i=1;i<=size(I);i++){print("INPUT="+string(I[i]));}\n'
    script+='degBound=8;option(redSB);matrix T;ideal G=liftstd(I,T);for(h=1;h<=size(G);h++){if(G[h]!=0&&deg(G[h])==0){chosen=h;break;}}\n'
    script+='if(chosen!=0){matrix W[nrows(T)][1];for(i=1;i<=nrows(T);i++){W[i,1]=T[i,chosen]/leadcoef(G[chosen]);}matrix II[1][size(I)]=I;matrix error=II*W-matrix(ideal(1));if(size(ideal(error))!=0){print("NATIVE_PRODUCT_FAILED");quit;}print("WEIGHTS_START");for(i=1;i<=nrows(W);i++){count=count+size(W[i,1]);if(count>100000){print("TERM_CAP");quit;}print(string(W[i,1]));}print("WEIGHTS_END");quit;}\n'
    script+='print("GB_START");for(j=1;j<=size(G);j++){count=count+size(G[j]);if(count>100000){print("TERM_CAP");quit;}print(string(G[j]));}print("GB_END");print("LIFT_START");for(i=1;i<=nrows(T);i++){for(j=1;j<=ncols(T);j++){count=count+size(T[i,j]);if(count>100000){print("TERM_CAP");quit;}if(T[i,j]!=0){print(string(i)+","+string(j)+"="+string(T[i,j]));}}}print("LIFT_END");quit;\n'
    path=work/'input.sing';path.write_text(script);out=work/'native.out';env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    try:
        with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=35)
        lines=out.read_text().splitlines();assert [fmpq_mpoly(q.split('=',1)[1],ctx)for q in lines if q.startswith('INPUT=')]==I
        report={'native_returncode':r.returncode,'names':names,'original_inputs':list(map(str,I)),'P_polynomial':str(P)}
        if'WEIGHTS_START'in lines and'WEIGHTS_END'in lines:
            weights=[fmpq_mpoly(q,ctx)for q in lines[lines.index('WEIGHTS_START')+1:lines.index('WEIGHTS_END')]];assert len(weights)==len(I)and sum(len(w)for w in weights)<=100000
            assert sum((q*w for q,w in zip(I,weights)),ctx.constant(0))==ctx.constant(1)
            report.update(status='EXACT_P_NORMALIZED_UNIT_DISCOVERY',weights=list(map(str,weights)))
        elif'GB_START'in lines and'GB_END'in lines:
            G=[fmpq_mpoly(q,ctx)for q in lines[lines.index('GB_START')+1:lines.index('GB_END')]];report.update(status='BOUNDED_P_NORMALIZED_BASIS_PROPOSAL',basis=list(map(str,G)))
            if'LIFT_START'in lines and'LIFT_END'in lines:
                changes={}
                for q in lines[lines.index('LIFT_START')+1:lines.index('LIFT_END')]:
                    ij,text=q.split('=',1);i,j=map(int,ij.split(','));changes[(i-1,j-1)]=fmpq_mpoly(text,ctx)
                assert sum(len(g)for g in G)+sum(len(q)for q in changes.values())<=100000
                for j,g in enumerate(G):assert sum((I[i]*changes.get((i,j),ctx.constant(0))for i in range(len(I))),ctx.constant(0))==g
                report.update(status='EXACT_P_NORMALIZED_POSITIVE_BASIS_NOT_YET_BUCHBERGER',positive_change={str(i)+','+str(j):str(q)for(i,j),q in changes.items()})
        else:report.update(status='BOUNDED_P_NORMALIZED_STOP_NO_CANDIDATE_CLASSIFICATION')
    except BaseException as error:report={'status':'BOUNDED_P_NORMALIZED_STOP_NO_CANDIDATE_CLASSIFICATION','error':repr(error)}
    report.update(seconds=time.monotonic()-start,limits=['Only P=1 closed-point coverage by cube-root top scaling is asserted.','Positive basis needs full Buchberger and input reduction before any candidate count.']);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
