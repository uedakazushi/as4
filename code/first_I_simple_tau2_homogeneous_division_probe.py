#!/usr/bin/env python3
"""Direct polynomial-division positive identities in the homogeneous quotient.

The stopped lift(G,V) recomputed a standard basis. This new method uses
only explicit division by the already-built G and verifies the full product.

No inverseP variable. Targets have degrees3,6,7,within the existing degree8
ceiling. A returned positive identity is multiplied independently in full.
"""
import json,os,resource,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_tau2_residual_lift import read_constant
import itertools


def run():
    start=time.monotonic();work=ROOT/'work/first_I_simple_tau2_homogeneous_division';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=ROOT/'work/first_I_simple_tau2_two_linear';ns,nt,cols=read_constant(parent/'original.bin');assert(ns,nt)==(1320,1)
    ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(10)));U=ctx.gens();zero=ctx.constant(0)
    def polynomial(key,quad=False):
        terms={}
        for row,c in cols[key].items():
            m=[(row>>(4*i))&15 for i in range(10)];assert sum(m)==4
            if quad:m[0]-=2;assert min(m)>=0
            terms[tuple(m)]=c
        return ctx.from_dict(terms)
    pfs=json.loads((parent/'Pf_subset.json').read_text())['selected_original_Pf_source_keys']
    I=[polynomial(55*j,True)for j in range(15)]+[polynomial(j)for j in pfs]
    target=polynomial(1320);B=U[0]-4*U[1]+U[2]+6*U[4]-2*U[8]+2*U[9];P,remainder=divmod(target,B);assert not remainder and P.total_degree()==3
    targets=[P,P**2,P*target]
    script='ring R=0,('+','.join(ctx.names())+'),dp;short=0;ideal I='+','.join(map(str,I))+';ideal targets='+','.join(map(str,targets))+';int i;int j;\n'
    script+='for(i=1;i<=size(I);i++){print("INPUT="+string(I[i]));}for(i=1;i<=size(targets);i++){print("TARGET="+string(targets[i]));}\n'
    script+='degBound=8;matrix T;ideal G=liftstd(I,T);print("BASIS_READY");matrix II[1][size(I)]=I;\n'
    script+='for(j=1;j<=size(targets);j++){ideal V=targets[j];ideal residual=reduce(V,G);if(size(residual)==0){list DD=division(V,G);matrix C=DD[1];matrix W=T*C;matrix error=II*W-matrix(V);if(size(ideal(error))==0){print("POSITIVE_START="+string(j));for(i=1;i<=nrows(W);i++){print(string(W[i,1]));}print("POSITIVE_END="+string(j));}else{print("NATIVE_IDENTITY_FAILED="+string(j));}}else{print("TARGET_UNRESOLVED="+string(j));}}quit;\n'
    path=work/'input.sing';path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    out=work/'native.out'
    try:
        with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limit,timeout=35)
        lines=out.read_text().splitlines();read=[fmpq_mpoly(q.split('=',1)[1],ctx)for q in lines if q.startswith('INPUT=')];assert read==I
        readT=[fmpq_mpoly(q.split('=',1)[1],ctx)for q in lines if q.startswith('TARGET=')];assert readT==targets
        records=[]
        for j,target in enumerate(targets,1):
            lo,hi='POSITIVE_START='+str(j),'POSITIVE_END='+str(j)
            if lo in lines and hi in lines:
                weights=[fmpq_mpoly(q,ctx)for q in lines[lines.index(lo)+1:lines.index(hi)]];assert len(weights)==len(I)and sum(len(w)for w in weights)<=100000
                assert sum((q*w for q,w in zip(I,weights)),zero)==target
                bad=weights[:];at=next(i for i,q in enumerate(I)if q);bad[at]+=ctx.constant(1);assert sum((q*w for q,w in zip(I,bad)),zero)!=target
                records.append({'target':j,'status':'EXACT_FULL_COEFFICIENT_POSITIVE_MEMBERSHIP_DISCOVERY','weights':list(map(str,weights)),'actual_changed_weight_rejected':True})
            else:records.append({'target':j,'status':'NO_POSITIVE_MEMBERSHIP_WITHIN_EXISTING_DEGREE8_30S_GATES'})
        report={'status':'BOUNDED_HOMOGENEOUS_POWER_DISCOVERY','native_returncode':r.returncode,'original_inputs':list(map(str,I)),'targets':list(map(str,targets)),'selected_original_Pf_source_keys':pfs,'actual_input_target_roundtrip':True,'records':records}
    except BaseException as error:report={'status':'BOUNDED_HOMOGENEOUS_POWER_STOP','error':repr(error)}
    report.update(seconds=time.monotonic()-start,limits=['Only full independently multiplied positive identities are evidence;nonzero truncated residuals are not full nonmembership.','No AS sufficiency,closed candidate count or whole AS4 classification inferred.']);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
