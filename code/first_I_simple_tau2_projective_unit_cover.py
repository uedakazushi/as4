#!/usr/bin/env python3
"""Ten disjoint projective charts of the proved two-linear kernel.

Use more original Pfaffians and put inverseP last. Each native call keeps
30s/degree8/100000terms/2GiB;only a full positive unit identity excludes a chart.
"""
import itertools,json,os,resource,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_tau2_residual_lift import read_constant


def run():
    start=time.monotonic();work=ROOT/'work/first_I_simple_tau2_projective_cover';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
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
    source=[polynomial(55*j,True)for j in range(15)]+[polynomial(j)for j in pfs]
    T=polynomial(1320);B=U[0]-4*U[1]+U[2]+6*U[4]-2*U[8]+2*U[9];P,rem=divmod(T,B);assert not rem
    order=[9,4,0,1,2,3,5,6,7,8];records=[];env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    for chart,pivot in enumerate(order):
        free=order[chart+1:];names=tuple('u'+str(j)for j in free)+('invP',);small=fmpq_mpoly_ctx.get(names);gens=small.gens();invP=gens[-1];z=small.constant(0);one=small.constant(1);images=[z]*10
        for j,q in zip(free,gens[:-1]):images[j]=q
        images[pivot]=one;I=[q.compose(*images)for q in source];I=[q for q in I if q]+[invP*P.compose(*images)-one]
        folder=work/('chart'+str(chart));folder.mkdir(exist_ok=True)
        script='ring R=0,('+','.join(names)+'),dp;short=0;ideal I='+','.join(map(str,I))+';int i;int h;int chosen=0;for(i=1;i<=size(I);i++){print("INPUT="+string(I[i]));}\n'
        script+='degBound=8;matrix T;ideal G=liftstd(I,T);for(h=1;h<=size(G);h++){if(G[h]!=0&&deg(G[h])==0){chosen=h;break;}}if(chosen==0){print("NO_UNIT_WITHIN_DEGREE8");quit;}\n'
        script+='matrix W[nrows(T)][1];for(i=1;i<=nrows(T);i++){W[i,1]=T[i,chosen]/leadcoef(G[chosen]);}matrix II[1][size(I)]=I;matrix error=II*W-matrix(ideal(1));if(size(ideal(error))!=0){print("NATIVE_PRODUCT_FAILED");quit;}print("WEIGHTS_START");for(i=1;i<=nrows(W);i++){print(string(W[i,1]));}print("WEIGHTS_END");quit;\n'
        path=folder/'input.sing';path.write_text(script);out=folder/'native.out'
        try:
            with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limit,timeout=35)
            lines=out.read_text().splitlines();back=[fmpq_mpoly(q.split('=',1)[1],small)for q in lines if q.startswith('INPUT=')];assert back==I,'all chart inputs must roundtrip'
            record={'chart':chart,'earlier_zero_coordinates':order[:chart],'unit_coordinate':pivot,'free_coordinates':free,'native_returncode':r.returncode,'all_input_roundtrip':True}
            if 'WEIGHTS_START'in lines and'WEIGHTS_END'in lines:
                weights=[fmpq_mpoly(q,small)for q in lines[lines.index('WEIGHTS_START')+1:lines.index('WEIGHTS_END')]];assert len(weights)==len(I)and sum(len(w)for w in weights)<=100000
                assert sum((q*w for q,w in zip(I,weights)),z)==one
                bad=weights[:];bad[-1]+=one;assert sum((q*w for q,w in zip(I,bad)),z)!=one
                record.update(status='EXACT_CHART_UNIT_DISCOVERY_ALL_COEFFICIENTS',inputs=list(map(str,I)),weights=list(map(str,weights)),actual_changed_weight_rejected=True)
            else:record.update(status='BOUNDED_CHART_UNRESOLVED_NOT_EXCLUDED')
        except BaseException as error:record={'chart':chart,'unit_coordinate':pivot,'status':'BOUNDED_CHART_UNRESOLVED_NOT_EXCLUDED','error':repr(error)}
        records.append(record);print('TAU2_PROJECTIVE_CHART',chart,'pivot',pivot,record['status'],'seconds',time.monotonic()-start,flush=True)
        (folder/'report.json').write_text(json.dumps(record,indent=2)+'\n')
    status='ALL_TEN_PROJECTIVE_CHARTS_POSITIVE_UNIT_DISCOVERY' if all(q['status']=='EXACT_CHART_UNIT_DISCOVERY_ALL_COEFFICIENTS'for q in records)else'PARTIAL_PROJECTIVE_COVER_DISCOVERY_NO_ALL_CLOSED_EXCLUSION'
    report={'status':status,'chart_order':order,'original_input_source_keys':list(range(15))+pfs,'P_polynomial':str(P),'charts':records,'seconds':time.monotonic()-start,'limits':['Every excluded chart has an independently multiplied positive unit;unresolved charts remain open.','Original-source regeneration and selectedP comparison still required before theorem adoption.']};(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(status,'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
