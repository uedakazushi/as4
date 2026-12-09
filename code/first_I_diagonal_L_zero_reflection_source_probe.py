"""Bounded new original L0 source in the actual J eigenspaces; WIP only.

QQ[s],all12 original top variables.120s/2GiB per stage,degree100/40000bit,
100000 terms/poly;no generic threeL condition or native >250 call.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive


def prepare():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));ss=sp.Symbol('s');old=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');J=sp.Matrix([[sp.sympify(c).subs({'x':ss*ss-1,'y':ss*ss-1,'t':ss})for c in row]for row in old['reflection_T']]);cols=[]
    for e in[1,-1]:
        vv=(J-e*sp.eye(12)).nullspace();assert len(vv)==(5 if e==1 else 7)
        for v in vv:
            d=sp.lcm([sp.denom(sp.cancel(a))for a in v]);cols.append(v.applyfunc(lambda a:sp.cancel(a*d)))
    S=sp.Matrix.hstack(*cols);assert (J*S-S*sp.diag(*([1]*5+[-1]*7))).applyfunc(sp.expand)==sp.zeros(12);det=sp.factor(S.det());assert det==16384*ss**8*(ss-1)*(ss+1)*(ss*ss-2)**4
    B=fmpq_mpoly_ctx.get(tuple('w'+str(j)for j in range(12))+('s',));*w,s=B.gens();zero=B.constant(0);one=B.constant(1)
    def pol(e):return sum((B.constant(fmpq(str(c)))*s**m[0]for m,c in sp.Poly(e,ss).terms()),zero)
    images=[sum((pol(c)*a for c,a in zip(row,w)),zero)for row in S.tolist()];n=s*s-1;D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    def bound(q):
        dd=q.to_dict();assert len(dd)<=100000;assert all(m[-1]<=100 and abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for m,c in dd.items());return q
    def par(text):return fmpq_mpoly(text,pc).compose(n,n,s)
    C=[[zero]*12 for _ in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=bound(sum((par(c)*a for c,a in zip(row,images)),zero));C[j][i]=-C[i][j]
    @functools.cache
    def pf(ids):
        if not ids:return one
        return bound(sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero))
    Q=[bound(fmpq_mpoly(text,qc).compose(*(images+[n,n,s])))for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]];mons=[tuple(x.count(j)for j in range(12))for x in itertools.combinations_with_replacement(range(12),4)];rows=[[m for m in mons if sum(m[5:])%2==r]for r in[0,1]];packed=[];metadata=[]
    def split(q,label):
        out=[{},{}]
        for m,c in q.to_dict().items():key=tuple(map(int,m[:12]));out[sum(key[5:])%2].setdefault(key,{})[int(m[-1])]=c
        for parity,dd in enumerate(out):
            if not dd:continue
            dd={m:fmpq_poly([a.get(j,0)for j in range(max(a)+1)])for m,a in dd.items()};packed.append(dd);metadata.append({'source':label,'parity':parity})
    for a,q in enumerate(Q):
        for i in range(12):
            for j in range(i,12):split(bound(q*w[i]*w[j]),['Q',a,i,j])
    print('L0_REFLECTION_Q_PREPARED',len(packed),'seconds',time.monotonic()-start,flush=True)
    for a,ids in enumerate(itertools.combinations(range(12),8)):
        split(pf(ids),['Pf',a]);
        if a%50==0:print('L0_REFLECTION_PF',a,'seconds',time.monotonic()-start,flush=True)
    targets=[bound(pf(tuple(range(6)))*sum((par(c)*a for c,a in zip(row,images)),zero))for row in D['linear_rows']];report={'status':'EXACT_ORIGINAL_L0_REFLECTION_SPLIT_SOURCE_ONLY_NO_MEMBERSHIP_OR_AS_CLAIM','basis_matrix':[[str(c)for c in row]for row in S.tolist()],'basis_determinant':str(det),'eigenspace_dimensions':[5,7],'quartic_row_dimensions':list(map(len,rows)),'columns':metadata,'generic_PL_not_proved':True,'seconds':time.monotonic()-start};folder=ROOT/'work/Lzero_original_reflection_source';folder.mkdir(exist_ok=True);(folder/'source.json').write_text(json.dumps(report,indent=2)+'\n')
    # Source images under the involution are positive necessary sources by
    # the retained actual generator congruence. No ideal upper bound follows
    # from the following finite pivot calculation.
    p=1009
    def mod(q):
        c=q(3);return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p
    for parity in[0,1]:
        cc=[j for j,m in enumerate(metadata)if m['parity']==parity];M=nmod_mat([[mod(packed[j].get(m,fmpq_poly([])))for j in cc]for m in rows[parity]],p);A,rank=M.rref();pc=[next(j for j in range(M.ncols())if A[i,j])for i in range(rank)];C0=nmod_mat([[M[i,j]for i in range(M.nrows())]for j in pc],p);A0,rank2=C0.rref();rr=[next(j for j in range(C0.ncols())if A0[i,j])for i in range(rank2)];assert rank==rank2;data={'label':'L0_reflection_original','parity':parity,'order':rank,'rows':[rows[parity][j]for j in rr],'column_indices':[cc[j]for j in pc],'entries':[[[i,j,list(map(str,q.coeffs()))]for j,k in enumerate([cc[a]for a in pc])if(q:=packed[k].get(m))]for i,m in enumerate([rows[parity][j]for j in rr])],'diagnostic_only':True};(folder/f'block{parity}.json').write_text(json.dumps(data,indent=2)+'\n');print('L0_REFLECTION_FINITE_BLOCK',parity,rank,'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);return report


if __name__=='__main__':prepare()
