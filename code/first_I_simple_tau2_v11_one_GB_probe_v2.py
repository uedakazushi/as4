#!/usr/bin/env python3
"""Export the already-small last-variable-inverse chart's positive basis.

30s/degree8/100000 terms,2GiB/64MiB output. No dimensions or finite-point
count are accepted until global S pairs and both ideal inclusions are checked.
"""
import json,os,resource,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();work=ROOT/'work/first_I_simple_tau2_v11_one_GB_v2';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    original=(ROOT/'work/first_I_simple_tau2_projective_cover/chart0/native.out').read_text().splitlines();names=('u4','u0','u1','u2','u3','u5','u6','u7','u8','invP');ctx=fmpq_mpoly_ctx.get(names)
    I=[fmpq_mpoly(q.split('=',1)[1],ctx)for q in original if q.startswith('INPUT=')];assert len(I)==55
    script='ring R=0,('+','.join(names)+'),dp;short=0;ideal I='+','.join(map(str,I))+';int i;int j;int count=0;for(i=1;i<=size(I);i++){print("INPUT="+string(I[i]));}\n'
    script+='degBound=8;option(redSB);matrix T;ideal G=liftstd(I,T);print("GB_START");for(j=1;j<=size(G);j++){count=count+size(G[j]);if(count>100000){print("TERM_CAP");quit;}print(string(G[j]));}print("GB_END");\n'
    script+='print("LIFT_START");for(i=1;i<=nrows(T);i++){for(j=1;j<=ncols(T);j++){count=count+size(T[i,j]);if(count>100000){print("TERM_CAP");quit;}if(T[i,j]!=0){print(string(i)+","+string(j)+"="+string(T[i,j]));}}}print("LIFT_END");quit;\n'
    path=work/'input.sing';path.write_text(script);out=work/'native.out';env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    try:
        with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=35)
        lines=out.read_text().splitlines();back=[fmpq_mpoly(q.split('=',1)[1],ctx)for q in lines if q.startswith('INPUT=')];assert back==I
        if'GB_END'not in lines or'LIFT_END'not in lines:report={'status':'BOUNDED_GB_EXPORT_STOP_NO_STANDARD_BASIS_PROOF','native_returncode':r.returncode}
        else:
            G=[fmpq_mpoly(q,ctx)for q in lines[lines.index('GB_START')+1:lines.index('GB_END')]];changes={}
            for q in lines[lines.index('LIFT_START')+1:lines.index('LIFT_END')]:
                ij,text=q.split('=',1);i,j=map(int,ij.split(','));assert 1<=i<=len(I)and 1<=j<=len(G);changes[(i-1,j-1)]=fmpq_mpoly(text,ctx)
            assert sum(len(q)for q in G)+sum(len(q)for q in changes.values())<=100000
            for j,g in enumerate(G):assert sum((I[i]*changes.get((i,j),ctx.constant(0))for i in range(len(I))),ctx.constant(0))==g
            report={'status':'EXACT_POSITIVE_BASIS_DISCOVERY_NOT_YET_BUCHBERGER','names':names,'original_inputs':list(map(str,I)),'basis':list(map(str,G)),'positive_change':{str(i)+','+str(j):str(q)for(i,j),q in changes.items()},'all_full_polynomial_positive_identities_exact':True,'native_returncode':r.returncode}
    except BaseException as error:report={'status':'BOUNDED_GB_EXPORT_STOP_NO_STANDARD_BASIS_PROOF','error':repr(error)}
    report.update(seconds=time.monotonic()-start,limits=['All S pairs and original-input reduction remain required even for a fully positive basis.','No candidate count or AS regularity inferred.']);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
