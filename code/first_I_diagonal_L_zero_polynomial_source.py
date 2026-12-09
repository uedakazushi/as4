"""Actual conditional original source over QQ[s],n=s^2-1,t=s.

120s/2GiB,each parameter degree<=100,100000terms/poly.
This is source preparation,not a generic or all-closed membership proof.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_diagonal_original_boundary_ranks import conditional_source
from first_I_reflected_regular_points import ROOT,archive


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');B=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9))+('s',));*u,s=B.gens();zero=B.constant(0);one=B.constant(1);n=s*s-1;t=s;pc=fmpq_mpoly_ctx.get(('x','y','t'));oc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    def par(text):return fmpq_mpoly(text,pc).compose(n,n,t)
    L=[[par(c)for c in row]for row in D['linear_rows']];G=[[zero]*3 for _ in range(12)];G[0][0]=-one/2;G[2][0]=n/2;G[7][0]=one/4;G[2][1]=3*one/2;G[10][2]=one;assert all(sum((L[i][k]*G[k][j]for k in range(12)),zero)==int(i==j)for i in range(3)for j in range(3));free=[0,1,3,4,5,6,8,9,11];images=[sum(((int(i==j)-sum((G[i][k]*L[k][j]for k in range(3)),zero))*u[a]for a,j in enumerate(free)),zero)for i in range(12)];assert all(not sum((a*b for a,b in zip(row,images)),zero)for row in L);C=[[zero]*12 for _ in range(12)]
    def bound(q,d):
        dd=q.to_dict();assert len(dd)<=100000 and all(sum(m[:9])==d and int(m[9])<=100 and abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for m,c in dd.items());return q
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=bound(sum((par(a)*b for a,b in zip(row,images)),zero),1);C[j][i]=-C[i][j]
    @functools.cache
    def pf(ix):
        if not ix:return one
        return bound(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero),len(ix)//2)
    Q=[bound(fmpq_mpoly(text,oc).compose(*(images+[n,n,t])),2)for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]];Pf=[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)))
    # Cross-check every specialization against the separately regenerated finite source.
    p=1009;FB,FQ,data,mons,FP=conditional_source(p,8,3)
    def finite(q):
        dd={}
        for m,c in q.to_dict().items():key=tuple(map(int,m[:9]));dd[key]=(dd.get(key,0)+int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(3,int(m[9]),p))%p
        return FB.from_dict(dd)
    assert all(finite(a)==b for a,b in zip(Q,FQ))and finite(P)==FP;assert all(finite(a).to_dict()=={m:c for m,c in b.items()if c}for a,b in zip(Pf,data[675:]));rr=nmod_mat([[int(q.get(m,0))for q in data]for m in mons],p).rref();A,rank=rr;sel=[next(j for j in range(A.ncols())if A[i,j])for i in range(rank)];selected=[j-675 for j in sel if j>=675];print('L0_POLYNOMIAL_SOURCE_READY','rank',rank,'independent additionalPf',len(selected),'max_s_degree',max(int(q.degrees()[9])for q in Q+Pf+[P]),'seconds',time.monotonic()-start,flush=True);signal.alarm(0);return B,Q,Pf,P,selected


def export():
    B,Q,Pf,P,sel=construct();folder=ROOT/'work/first_I_diagonal_L_zero_function_field';folder.mkdir(exist_ok=True)
    def text(q):return str(q).replace('**','^')
    sources=Q+[Pf[j]for j in sel];header='ring r=(1009,s),(u0,u1,u2,u3,u4,u5,u6,u7,u8,z),dp;\noption(redSB);\n'
    command=header+'ideal I='+','.join(text(q)for q in sources)+',z*('+text(P)+')-1;\nideal G=std(I);\nprint("L0_FUNCTION_FIELD_GB");\nprint(size(G));\nprint(dim(G));\nprint(vdim(G));\nprint(G);\nideal allPf='+','.join(text(q)for q in Pf)+';\nideal rem=reduce(allPf,G);\nprint("ALL495_PF_REMAINDER");\nprint(rem);\nexit;\n';(folder/'finite_function_field.sing').write_text(command);(folder/'source_report.json').write_text(json.dumps({'status':'ACTUAL_QQ_s_CONDITIONAL_SOURCE_FINITE_FUNCTION_FIELD_PROBE_PREPARED','selected_Pf_indices':sel,'source_count':15+len(sel)+1,'all495_source_count':495,'no_membership_or_AS_claim':True},indent=2)+'\n');return folder

if __name__=='__main__':export()
