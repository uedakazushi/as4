#!/usr/bin/env python3
"""Original tau2 rank6/Punit candidates after proved L0,L2 only.

Two projective strata v11=1 andv11=0;no L1 or constructed-family equations.
Native30s/chart,degree8,2GiB,64MiB output;truncated GB is discovery only.
"""
import itertools,json,os,resource,signal,subprocess,time
from functools import cache
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();work=ROOT/'work/first_I_simple_xy_one_tau2_candidates';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    family=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')
    qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json')
    pc=fmpq_mpoly_ctx.get(('x','y','t'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)));V=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
    b=[0,1,0,1,1,0,1,0,1,0,0,1];w=[1,1,0,1,0,0,1,0,1,1,0,1]
    C=[[zero for j in range(12)]for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):
        for k,text in enumerate(row):
            for ex,c in fmpq_mpoly(text,pc).to_dict().items():
                power=ex[2]+b[k]+w[i]+w[j];assert not power%2
                C[i][j]+=c*2**(power//2)*V[k]
        C[j][i]=-C[i][j]
    @cache
    def pf(ids):
        if not ids:return one
        return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));border=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]
    old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    def descend(text):
        data=[(e[:12],e[-1]+sum(b[j]*e[j]for j in range(12)),c)for e,c in fmpq_mpoly(text,old).to_dict().items()]
        if not data:return zero
        assert len({p%2 for m,p,c in data})==1;lo=min(p for m,p,c in data)
        out=zero
        for m,p,c in data:out+=ctx.from_dict({m:c*2**((p-lo)//2)})
        return out
    Q=[descend(q)for q in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]]
    L=[descend(str(sum((fmpq_mpoly(c,old)*old.gen(j)for j,c in enumerate(row)),old.constant(0))))for row in family['linear_rows']]
    small=fmpq_mpoly_ctx.get(('invP',)+tuple('u'+str(j)for j in range(9)));invP,*u=small.gens();z=small.constant(0);o=small.constant(1)
    free=[0,1,2,3,4,5,6,8,9];results=[]
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limits():
        resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    for v11 in[1,0]:
        folder=work/('v11_'+str(v11));folder.mkdir(exist_ok=True);images=[z]*12
        for k,q in zip(free,u):images[k]=q
        images[11]=o*v11
        images[7]=-images[1]+images[11]+images[3]/2+3*images[4]/2+images[5]-images[6]-2*images[8]+images[9]
        images[10]=-images[3]+images[4]-2*images[5]+6*images[6]+4*images[8]-2*images[9]
        assert not L[0].compose(*images)and not L[2].compose(*images)
        inputs=[q.compose(*images)for q in Q+border]+[invP*P.compose(*images)-o];inputs=[q for q in inputs if q]
        script='ring r=0,('+','.join(small.names())+'),dp;\nideal I='+','.join(map(str,inputs))+';\nint h;for(h=1;h<=size(I);h++){print("INPUT="+string(I[h]));}\n'
        script+='degBound=8;option(redSB);ideal G=std(I);print("GB_START");for(h=1;h<=size(G);h++){print(string(G[h]));}print("GB_END");print("DIM="+string(dim(G)));print("VDIM="+string(vdim(G)));quit;\n'
        source=folder/'input.sing';source.write_text(script);out=folder/'native.out'
        try:
            with out.open('w')as fp:result=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(source)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=35)
            lines=out.read_text().splitlines();read=[fmpq_mpoly(line.split('=',1)[1],small)for line in lines if line.startswith('INPUT=')];assert read==inputs,'every original input must roundtrip'
            record={'v11':v11,'returncode':result.returncode,'input_count':len(inputs),'all_input_roundtrip':True}
            if 'GB_START'in lines and'GB_END'in lines:
                polynomials=[fmpq_mpoly(text,small)for text in lines[lines.index('GB_START')+1:lines.index('GB_END')]]
                assert sum(len(p)for p in polynomials)<=100000
                record.update(status='TRUNCATED_GB_DISCOVERY_NOT_ADOPTED',basis=list(map(str,polynomials)),reported_invariants=[v for v in lines if v.startswith(('DIM=','VDIM='))])
            else:record.update(status='BOUNDED_NATIVE_STOP_NO_CANDIDATE_EXHAUSTION')
        except BaseException as error:record={'v11':v11,'status':'BOUNDED_NATIVE_STOP_NO_CANDIDATE_EXHAUSTION','error':repr(error)}
        results.append(record);print('ORIGINAL_TAU2_CANDIDATE_CHART',v11,record['status'],'seconds',time.monotonic()-start,flush=True)
    report={'status':'BOUNDED_ORIGINAL_TAU2_CANDIDATE_DISCOVERY','charts':results,'limits':['No L1 or constructed-family restriction imposed.','Degree8-truncated GB,dimensions and any point count are discovery only until all S pairs and both ideal inclusions are proved.'],'seconds':time.monotonic()-start}
    (work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
