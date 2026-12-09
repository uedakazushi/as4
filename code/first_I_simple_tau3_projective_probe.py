#!/usr/bin/env python3
"""All nine projective charts of the proved three-L kernel,new tau3 input.

Each native30s/degree8/100000terms/2GiB/64MiB. Boundary exclusions require
full positive unit products;the main affine basis requires exact completion.
"""
import json,os,resource,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau3_closed_source import generate


def run():
    begin=time.monotonic();work=ROOT/'work/first_I_simple_tau3_projective';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();ctx,Q,Pf,P,meta=generate();assert meta['v11_coordinate']==8;order=[8,0,1,2,3,4,5,6,7];source=Q+Pf[:15];env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD';records=[]
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    for chart,pivot in enumerate(order):
        folder=work/('chart'+str(chart));folder.mkdir(exist_ok=True);free=order[chart+1:];names=tuple('u'+str(i)for i in range(len(free)))+('invP',);small=fmpq_mpoly_ctx.get(names);zero=small.constant(0);one=small.constant(1);images=[zero]*9;images[pivot]=one
        for i,z in zip(free,small.gens()[:-1]):images[i]=z
        I=[q.compose(*images)for q in source];I=[q for q in I if q]+[small.gens()[-1]*P.compose(*images)-one]
        script='ring R=0,('+','.join(names)+'),dp;short=0;ideal I='+','.join(map(str,I))+';int i;int j;int count=0;int chosen=0;for(i=1;i<=size(I);i++){print("INPUT="+string(I[i]));}\n'
        if chart==0:
            script+='degBound=8;option(redSB);ideal G=std(I);print("GB_START");for(i=1;i<=size(G);i++){count=count+size(G[i]);if(count>100000){print("TERM_CAP");quit;}print(string(G[i]));}print("GB_END");quit;\n'
        else:
            script+='degBound=8;matrix T;ideal G=liftstd(I,T);for(j=1;j<=size(G);j++){if(G[j]!=0&&deg(G[j])==0){chosen=j;break;}}if(chosen==0){print("NO_POSITIVE_UNIT");quit;}print("WEIGHTS_START");for(i=1;i<=nrows(T);i++){poly a=T[i,chosen]/leadcoef(G[chosen]);count=count+size(a);if(count>100000){print("TERM_CAP");quit;}print(string(a));}print("WEIGHTS_END");quit;\n'
        path=folder/'input.sing';path.write_text(script);out=folder/'native.out'
        try:
            with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=35)
            lines=out.read_text().splitlines();assert [fmpq_mpoly(q.split('=',1)[1],small)for q in lines if q.startswith('INPUT=')]==I
            record={'chart':chart,'pivot':pivot,'earlier_zero':order[:chart],'free_original_coordinates':free,'names':names,'inputs':list(map(str,I)),'native_returncode':r.returncode,'status':'BOUNDED_CHART_UNRESOLVED'}
            if chart==0 and'GB_END'in lines:record.update(status='SMALL_MAIN_AFFINE_BASIS_DISCOVERY_NOT_YET_POSITIVE_OR_COMPLETE',basis=lines[lines.index('GB_START')+1:lines.index('GB_END')])
            if chart>0 and'WEIGHTS_END'in lines:
                weights=[fmpq_mpoly(q,small)for q in lines[lines.index('WEIGHTS_START')+1:lines.index('WEIGHTS_END')]];assert len(weights)==len(I)and sum(len(w)for w in weights)<=100000;assert sum((w*q for w,q in zip(weights,I)),zero)==one
                bad=weights[:];bad[-1]+=one;assert sum((w*q for w,q in zip(bad,I)),zero)!=one
                record.update(status='FULL_ORIGINAL_CHART_POSITIVE_UNIT_DISCOVERY',weights=list(map(str,weights)),actual_changed_weight_rejected=True)
        except BaseException as error:record={'chart':chart,'pivot':pivot,'status':'BOUNDED_CHART_STOP_NO_EXCLUSION','error':repr(error)}
        records.append(record);(folder/'report.json').write_text(json.dumps(record,indent=2)+'\n');print('TAU3_PROJECTIVE_CHART',chart,record['status'],'seconds',time.monotonic()-begin,flush=True)
    report={'status':'TAU3_ORIGINAL_PROJECTIVE_CHART_DISCOVERY','metadata':meta,'source_Pf_indices':list(range(15)),'charts':records,'seconds':time.monotonic()-begin,'limits':['Main affine basis needs positive original membership and all S pairs.','Every boundary unit requires fresh original-source replay before adoption.']};(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
