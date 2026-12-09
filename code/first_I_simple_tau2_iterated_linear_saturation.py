#!/usr/bin/env python3
"""Finite positive P-linear saturation,with a strict variable drop per stage.

Original Q/Pf only;fixed closed tau2. Each stage≤715 monomial rows,1320
sources,715-square QQ solve,120s,2GiB;whole600s,at most10 strict drops.
Every positive P*linear identity is checked on the entire current coefficient
space. No native/CAS membership assertion is used.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq_mat,nmod_mat,fmpq_mpoly_ctx,fmpq
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau2_two_linear_source import generate


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_iterated_linear_saturation';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    cols,spec=generate(work);ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(10)));U=ctx.gens();mons=[tuple(w.count(i)for i in range(10))for w in itertools.combinations_with_replacement(range(10),4)]
    def poly(key,quad=False):
        out={}
        for j,c in cols[key].items():
            m=list(mons[j])
            if quad:m[0]-=2;assert min(m)>=0
            out[tuple(m)]=c
        return ctx.from_dict(out)
    Q=[poly(55*j,True)for j in range(15)];Pf=[poly(825+j)for j in range(495)];T=poly(1320);J=U[0]-4*U[1]+U[2]+6*U[4]-2*U[8]+2*U[9];P,rem=divmod(T,J);assert not rem
    images=list(U);records=[];status=None
    for stage in range(11):
        assert time.monotonic()-begin<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))))
        n=len(ctx.names());assert 1<=n<=10
        if not P:status='ALL_ORIGINAL_PUNIT_CANDIDATES_EXCLUDED_BY_POSITIVE_LINEAR_SATURATION';break
        mons=[tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),4)];where={m:j for j,m in enumerate(mons)};nr=len(mons);assert nr<=715
        S=[q*ctx.gen(i)*ctx.gen(j)for q in Q for i in range(n)for j in range(i,n)]+Pf;assert len(S)<=1320
        columns=[];normalizers=[]
        for q in S:
            if not q:columns.append({});normalizers.append([1,1]);continue
            den=math.lcm(*(int(c.denominator)for c in q.coeffs()));g=math.gcd(*(int(c*den)for c in q.coeffs()));assert g
            columns.append({where[m]:int(c*den)//g for m,c in q.to_dict().items()});normalizers.append([den,g])
        M=fmpq_mat([[col.get(r,0)for col in columns]for r in range(nr)]);rank=M.rank();assert rank<=715
        if not rank:status='LINEAR_SATURATION_STABLE_WITH_NONZERO_P';break
        chosen=None
        for prime in[1009,1013,1019,1021,1031,1033,1039,1049]:
            NN=nmod_mat([[col.get(r,0)%prime for col in columns]for r in range(nr)],prime);R,rr=NN.rref()
            if rr!=rank:continue
            keys=[next(j for j in range(len(columns))if R[i,j])for i in range(rank)];AA=nmod_mat([[columns[j].get(r,0)%prime for j in keys]for r in range(nr)],prime);RR,rr=AA.transpose().rref();assert rr==rank;rows=[next(j for j in range(nr)if RR[i,j])for i in range(rank)];chosen=(prime,keys,rows);break
        assert chosen is not None,'bounded good-prime basis selection'
        prime,keys,rows=chosen;targets=[{where[m]:c for m,c in(P*ctx.gen(j)).to_dict().items()}for j in range(n)]
        A=fmpq_mat([[columns[j].get(r,0)for j in keys]for r in rows]);B=fmpq_mat([[q.get(r,0)for q in targets]for r in rows]);W=A.solve(B)
        full=fmpq_mat([[columns[j].get(r,0)for j in keys]for r in range(nr)]);rhs=fmpq_mat([[q.get(r,0)for q in targets]for r in range(nr)]);E=rhs-full*W;ER,erank=E.rref();piv=[next(j for j in range(n)if ER[i,j])for i in range(erank)];free=[j for j in range(n)if j not in piv];positive=[];vectors=[]
        for j in free:
            v=[fmpq(0)]*n;v[j]=fmpq(1)
            for i,p in enumerate(piv):v[p]=-ER[i,j]
            vector=fmpq_mat([[a]for a in v]);weights=W*vector;assert full*weights==rhs*vector
            linear=sum((a*ctx.gen(h)for h,a in enumerate(v)),ctx.constant(0));positive.append({'linear':str(linear),'linear_vector':list(map(str,v)),'selected_source_weights':[str(weights[h,0])for h in range(rank)],'all_current_rows_exact':True});vectors.append(v)
        record={'stage':stage,'names':ctx.names(),'variables':n,'P':str(P),'Q':[str(q)for q in Q],'Pf':[str(q)for q in Pf],'source_count':len(S),'all_monomial_rows':nr,'exact_full_source_rank':rank,'source_normalizers':normalizers,'selected_source_keys':keys,'selected_minor_rows':rows,'prime_for_selection_only':prime,'positive_linears':positive}
        records.append(record);(work/('stage'+str(stage)+'.json')).write_text(json.dumps(record,indent=2)+'\n');print('EXACT_P_LINEAR_STAGE',stage,'variables',n,'rank',rank,'new_linears',len(vectors),'seconds',time.monotonic()-begin,flush=True)
        if not vectors:status='LINEAR_SATURATION_STABLE_WITH_NONZERO_P';break
        LR,lrank=fmpq_mat(vectors).rref();assert lrank==len(vectors);lp=[next(j for j in range(n)if LR[i,j])for i in range(lrank)];lf=[j for j in range(n)if j not in lp]
        if not lf:status='ALL_ORIGINAL_PUNIT_CANDIDATES_EXCLUDED_BY_POSITIVE_LINEAR_SATURATION';record['whole_kernel_zero']=True;break
        new=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(len(lf))));Z=new.gens();local=[new.constant(0)]*n
        for j,z in zip(lf,Z):local[j]=z
        for i,j in enumerate(lp):local[j]=-sum((LR[i,k]*local[k]for k in lf),new.constant(0))
        record['next_kernel_images']=list(map(str,local));(work/('stage'+str(stage)+'.json')).write_text(json.dumps(record,indent=2)+'\n')
        images=[q.compose(*local)for q in images];Q=[q.compose(*local)for q in Q];Pf=[q.compose(*local)for q in Pf];P=P.compose(*local);ctx=new
    assert status is not None
    report={'status':status,'base_source_metadata':spec,'stages':records,'remaining_names':ctx.names(),'original_ten_coordinate_images':list(map(str,images)),'remaining_Q':[str(q)for q in Q],'remaining_Pf':[str(q)for q in Pf],'remaining_P':str(P),'seconds':time.monotonic()-begin,'limits':['All variable restrictions come from positive P*linear identities and require Punit.','Stable nonzeroP is not candidate exhaustion or AS sufficiency.','Independent original-source stage replay still required before adoption.']}
    signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(status,'remaining_variables',len(ctx.names()),'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
