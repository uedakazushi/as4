#!/usr/bin/env python3
"""Reduced seven-variable affine candidate calculation,not an AS assertion.

Distinct input after a newly proved P^2-linear flag. Native30s/degree8,
100000 output terms,2GiB,64MiB. A basis alone is not a positive certificate.
"""
import json,os,resource,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def run():
    begin=time.monotonic();work=ROOT/'work/first_I_simple_tau2_seven_affine';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=json.loads((ROOT/'work/first_I_simple_tau2_iterated_P2_graded/report.json').read_text())['stages'][0]
    assert len(parent['names'])==8
    ctx=fmpq_mpoly_ctx.get(tuple(parent['names']));source=[fmpq_mpoly(q,ctx)for q in parent['original_Q']]+[fmpq_mpoly(parent['original_Pf'][j],ctx)for j in list(range(37))+[55,56]]
    assert parent['nine_coordinate_images'][8]=='w7'
    names=tuple('w'+str(j)for j in range(7))+('invP',);small=fmpq_mpoly_ctx.get(names);images=list(small.gens()[:-1])+[small.constant(1)]
    P=fmpq_mpoly(parent['P'],ctx).compose(*images);I=[q.compose(*images)for q in source];I=[q for q in I if q]+[small.gen(7)*P-1]
    script='ring R=0,('+','.join(names)+'),dp;short=0;ideal I='+','.join(map(str,I))+';int i;int count=0;for(i=1;i<=size(I);i++){print("INPUT="+string(I[i]));}\n'
    script+='degBound=8;option(redSB);ideal G=std(I);print("GB_START");for(i=1;i<=size(G);i++){count=count+size(G[i]);if(count>100000){print("TERM_CAP");quit;}print(string(G[i]));}print("GB_END");print("G_IS_STANDARD="+string(attrib(G,"isSB")));print("DIM="+string(dim(G)));quit;\n'
    path=work/'input.sing';path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    out=work/'native.out'
    try:
        with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=35)
        lines=out.read_text().splitlines();assert [fmpq_mpoly(q.split('=',1)[1],small)for q in lines if q.startswith('INPUT=')]==I
        report={'status':'BOUNDED_REDUCED_AFFINE_PROBE','native_returncode':r.returncode,'names':names,'inputs':list(map(str,I)),'P':str(P)}
        if 'GB_END'in lines:
            G=[fmpq_mpoly(q,small)for q in lines[lines.index('GB_START')+1:lines.index('GB_END')]]
            report.update(basis=list(map(str,G)),basis_terms=sum(len(g)for g in G),native_flags=[q for q in lines if q.startswith(('DIM=','G_IS_STANDARD='))])
    except BaseException as error:report={'status':'BOUNDED_REDUCED_AFFINE_STOP_NO_CONCLUSION','error':repr(error)}
    report.update(seconds=time.monotonic()-begin,limits=['No GB,ideal equality or closed point count accepted without independent exact replay.','No AS regularity or fullAS4 conclusion.'])
    (work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report.get('basis_terms'),report.get('native_flags'),report['seconds'],flush=True);return report


if __name__=='__main__':run()
