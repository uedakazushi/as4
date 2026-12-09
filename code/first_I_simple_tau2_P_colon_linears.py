#!/usr/bin/env python3
"""Whole linear part of (original quartic source span):P on the two-L plane.

Fresh constant QQ715x1320 data;one636-square solve with10 RHS,then a79x10
kernel. Every resulting P*linear identity is checked on all715 coefficients.
120s,2GiB;no old native solver gate is changed.
"""
import itertools,json,resource,signal,time
from flint import nmod_mat,fmpq_mat,fmpq_mpoly_ctx,fmpq
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau2_two_linear_source import generate


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_P_colon_linears';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    cols,metadata=generate(work);ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(10)));U=ctx.gens();mons=[tuple(w.count(i)for i in range(10))for w in itertools.combinations_with_replacement(range(10),4)];where={m:j for j,m in enumerate(mons)}
    target=ctx.from_dict({mons[r]:c for r,c in cols[1320].items()});J=U[0]-4*U[1]+U[2]+6*U[4]-2*U[8]+2*U[9];P,rem=divmod(target,J);assert not rem
    N=nmod_mat([[cols[j].get(r,0)%1009 for j in range(1320)]for r in range(715)],1009);R,rank=N.rref();assert rank==636;keys=[next(j for j in range(1320)if R[i,j])for i in range(rank)]
    selected=nmod_mat([[cols[j].get(r,0)%1009 for j in keys]for r in range(715)],1009);Rt,rr=selected.transpose().rref();assert rr==rank;rows=[next(j for j in range(715)if Rt[i,j])for i in range(rank)]
    polynomials=[P*u for u in U];targets=[{where[m]:c for m,c in q.to_dict().items()}for q in polynomials]
    A=fmpq_mat([[cols[j].get(r,0)for j in keys]for r in rows]);B=fmpq_mat([[q.get(r,0)for q in targets]for r in rows]);W=A.solve(B)
    large=fmpq_mat([[cols[j].get(r,0)for j in keys]for r in range(715)]);rhs=fmpq_mat([[q.get(r,0)for q in targets]for r in range(715)]);E=rhs-large*W
    er,erank=E.rref();piv=[next(j for j in range(10)if er[i,j])for i in range(erank)];free=[j for j in range(10)if j not in piv];records=[];L=[]
    for j in free:
        vector=[fmpq(0)]*10;vector[j]=fmpq(1)
        for i,p in enumerate(piv):vector[p]=-er[i,j]
        v=fmpq_mat([[c]for c in vector]);assert E*v==fmpq_mat(715,1);weights=W*v;linear=sum((c*u for c,u in zip(vector,U)),ctx.constant(0));total=large*weights;expected=rhs*v
        assert total==expected;changed=fmpq_mat(weights);changed[0,0]+=1;assert large*changed!=expected
        records.append({'linear':str(linear),'linear_vector':list(map(str,vector)),'selected_source_weights':[str(weights[i,0])for i in range(rank)],'all715_original_coefficients_exact':True,'actual_changed_weight_rejected':True});L.append(vector)
    # The previous PL1 obstruction must remain visible in this whole kernel.
    assert E*fmpq_mat([[c]for c in[1,-4,1,0,6,0,0,0,-2,2]])!=fmpq_mat(715,1)
    if L:
        lr,lrank=fmpq_mat(L).rref();assert lrank==len(L);lp=[next(j for j in range(10)if lr[i,j])for i in range(lrank)];lf=[j for j in range(10)if j not in lp];small=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(len(lf))));Z=small.gens();images=[small.constant(0)]*10
        for j,z in zip(lf,Z):images[j]=z
        for i,j in enumerate(lp):images[j]=-sum((lr[i,k]*images[k]for k in lf),small.constant(0))
        restricted=P.compose(*images);kernel={'pivot_columns':lp,'free_columns':lf,'whole_linear_kernel_images':list(map(str,images)),'restricted_P':str(restricted),'restricted_P_is_zero':not bool(restricted)}
    else:kernel={'free_columns':list(range(10)),'restricted_P_is_zero':False}
    report={'status':'EXACT_ALL_LINEAR_P_COLON_IDENTITIES_ON_SIMPLE_TAU2_TWO_LINEAR_PLANE','source_metadata':metadata,'selected_source_keys':keys,'selected_minor_rows':rows,'P_polynomial':str(P),'quotient_target_rank':erank,'linear_colon_dimension':len(records),'records':records,'remaining_kernel':kernel,'seconds':time.monotonic()-start,'limits':['Every positive identity is exact on all715 original coefficient rows.','Completeness of the whole colon uses the independently proved full-source rank636.','AS sufficiency and full classification remain separate unless restrictedP is identicallyzero.']}
    signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'dimension',len(records),'kernel',kernel,'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
