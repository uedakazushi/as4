#!/usr/bin/env python3
"""Positive small affine basis and exact rational Buchberger replay.

30s native,degree8,100000 total terms,2GiB/64MiB,120s replay.
"""
import itertools,json,os,resource,signal,subprocess,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def exact_check(names,inputs,basis,changes):
    ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='degrevlex');zero=ctx.constant(0)
    I=[fmpq_mpoly(q,ctx)for q in inputs];G=[fmpq_mpoly(q,ctx)for q in basis]
    T={(int(k.split(',')[0]),int(k.split(',')[1])):fmpq_mpoly(v,ctx)for k,v in (changes or {}).items()}
    assert sum(len(q)for q in G)+sum(len(q)for q in T.values())<=100000
    if changes is not None:
        for j,g in enumerate(G):assert sum((I[i]*T.get((i,j),zero)for i in range(len(I))),zero)==g
    G=[g/g.leading_coefficient()for g in G];leads=[next(g.terms())[0]for g in G];steps=0
    def reduce(p):
        nonlocal steps
        remainder=zero
        while p:
            steps+=1;assert steps<=1000000
            m,c=next(p.terms());assert sum(m)<=8 and len(p)<=100000
            j=next((j for j,l in enumerate(leads)if all(a>=b for a,b in zip(m,l))),None)
            term=ctx.from_dict({m:c})
            if j is None:remainder+=term;p-=term
            else:p-=ctx.from_dict({tuple(a-b for a,b in zip(m,leads[j])):c})*G[j]
        return remainder
    original_remainders=[{'input':i,'remainder':str(r)}for i,q in enumerate(I)if(r:=reduce(q))]
    nonzero=[]
    for i,j in itertools.combinations(range(len(G)),2):
        a=leads[i];b=leads[j];l=tuple(max(x,y)for x,y in zip(a,b))
        S=ctx.from_dict({tuple(x-y for x,y in zip(l,a)):fmpq(1)})*G[i]-ctx.from_dict({tuple(x-y for x,y in zip(l,b)):fmpq(1)})*G[j]
        r=reduce(S)
        if r:nonzero.append({'pair':[i,j],'remainder':str(r)})
    return {'all_positive_basis_identities_exact':changes is not None,'all_original_inputs_reduce_zero':not original_remainders,'original_remainders':original_remainders,'all_S_pairs':len(G)*(len(G)-1)//2,'nonzero_S_remainders':nonzero,'reduction_steps':steps,'complete_GB':not nonzero}


def run():
    begin=time.monotonic();work=ROOT/'work/first_I_simple_tau2_seven_affine_positive';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=json.loads((ROOT/'work/first_I_simple_tau2_seven_affine/report.json').read_text());names=parent['names'];ctx=fmpq_mpoly_ctx.get(tuple(names));I=[fmpq_mpoly(q,ctx)for q in parent['inputs']]
    script='ring R=0,('+','.join(names)+'),dp;short=0;ideal I='+','.join(map(str,I))+';int i;int j;int count=0;for(i=1;i<=size(I);i++){print("INPUT="+string(I[i]));}\n'
    script+='degBound=8;option(redSB);matrix T;ideal G=liftstd(I,T);print("GB_START");for(j=1;j<=size(G);j++){count=count+size(G[j]);if(count>100000){print("TERM_CAP");quit;}print(string(G[j]));}print("GB_END");\n'
    script+='print("LIFT_START");for(i=1;i<=nrows(T);i++){for(j=1;j<=ncols(T);j++){count=count+size(T[i,j]);if(count>100000){print("TERM_CAP");quit;}if(T[i,j]!=0){print(string(i-1)+","+string(j-1)+"="+string(T[i,j]));}}}print("LIFT_END");quit;\n'
    path=work/'input.sing';path.write_text(script);out=work/'native.out';env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    try:
        with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=35)
        lines=out.read_text().splitlines();assert [fmpq_mpoly(q.split('=',1)[1],ctx)for q in lines if q.startswith('INPUT=')]==I
        report={'status':'BOUNDED_SEVEN_AFFINE_POSITIVE_EXPORT_STOP','native_returncode':r.returncode,'names':names,'inputs':parent['inputs']}
        if 'GB_END'in lines and 'LIFT_END'in lines:
            G=lines[lines.index('GB_START')+1:lines.index('GB_END')];T=dict(q.split('=',1)for q in lines[lines.index('LIFT_START')+1:lines.index('LIFT_END')])
            signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));checks=exact_check(names,parent['inputs'],G,T);signal.alarm(0)
            report.update(status='EXACT_POSITIVE_SEVEN_AFFINE_BASIS_DISCOVERY',basis=G,positive_change=T,checks=checks)
    except BaseException as error:report={'status':'BOUNDED_SEVEN_AFFINE_POSITIVE_EXPORT_STOP','error':repr(error)}
    report.update(seconds=time.monotonic()-begin,limits=['Fresh original-source replay required before adoption.','AS sufficiency and fullAS4 are not inferred.'])
    (work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report.get('checks'),report['seconds'],flush=True);return report


if __name__=='__main__':run()
