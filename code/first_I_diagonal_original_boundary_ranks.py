"""Bounded finite conditional-source rank diagnostic,not an AS proof.

120s/2GiB,source495x1170,boundary330x1035;all original sources regenerated.
Input builder copied unchanged from the pinned conditional source up to
matrix selection;new operations only inspect the full finite ranks.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
def conditional_source(p,n,t):
    """Fresh polynomial threeL split and actual471/330 selected minors."""
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');names=tuple('v'+str(j)for j in range(12));pc=fmpq_mpoly_ctx.get(names+('x','y','t'));B=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)),p);u=B.gens();zero=B.constant(0)
    def terms(text):
        for m,c in fmpq_mpoly(text,pc).to_dict().items():yield tuple(map(int,m[:12])),int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p*pow(n,int(m[12]+m[13]),p)*pow(t,int(m[14]),p)%p
    def scalar(text):
        a=list(terms(text));assert all(not any(m)for m,c in a);return sum(c for m,c in a)%p
    L=[[scalar(text)for text in row]for row in D['linear_rows']];G=[[0]*3 for i in range(12)];inv2=pow(2,-1,p);G[0][0]=-inv2%p;G[2][0]=n*inv2%p;G[7][0]=pow(4,-1,p);G[2][1]=3*inv2%p;G[10][2]=1;assert all(sum(L[i][k]*G[k][j]for k in range(12))%p==int(i==j)for i in range(3)for j in range(3));free=[0,1,3,4,5,6,8,9,11];BB=[[(int(i==j)-sum(G[i][k]*L[k][j]for k in range(3)))%p for j in free]for i in range(12)];images=[sum((c*v for c,v in zip(row,u)),zero)for row in BB];assert all(not sum((c*v for c,v in zip(row,images)),zero)for row in L);assert images[0]+2*images[7]==u[0]and all(images[k]==u[j]for j,k in enumerate(free)if j)
    def evaluate(text):
        out=zero
        for m,c in terms(text):
            value=B.constant(c)
            for j,e in enumerate(m):
                if e:value*=images[j]**e
            out+=value
        return out
    C=[[zero]*12 for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        value=sum((scalar(text)*v for text,v in zip(row,images)),zero);C[i][j]=value;C[j][i]=-value
    @functools.cache
    def pf(ix):
        if not ix:return B.constant(1)
        return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    Q=[evaluate(text)for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]];mons2=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),2)];raw=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+[pf(ix)for ix in itertools.combinations(range(12),8)];data=[a.to_dict()for a in raw];mons=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),4)];return B,Q,data,mons,pf(tuple(range(6)))


def run(n=8,t=3,p=1009):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,Q,data,mons,P=conditional_source(p,n,t);u=B.gens();M=nmod_mat([[int(q.get(m,0))for q in data]for m in mons],p);r4=M.rank();mons2=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),2)];mons3=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),3)];q2=[q.to_dict()for q in Q];q3=[(q*x).to_dict()for q in Q for x in u];r2=nmod_mat([[int(q.get(m,0))for q in q2]for m in mons2],p).rank();r3=nmod_mat([[int(q.get(m,0))for q in q3]for m in mons3],p).rank();pair8=[m for m in mons2 if not m[8]];where={m:i for i,m in enumerate(mons2)};cols=[a*45+where[m]for a in range(15)for m in pair8]+list(range(675,1170));bmons=[m for m in mons if not m[8]];rb=nmod_mat([[int(data[j].get(m,0))for j in cols]for m in bmons],p).rank();out={'status':'FINITE_FULL_CONDITIONAL_RANK_DIAGNOSTIC_ONLY','p':p,'n':n,'t':t,'ranks_degree2_3_4':[r2,r3,r4],'Hilbert_degree2_3_4':[45-r2,165-r3,495-r4],'boundary_rank':rb,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_L_zero_full_conditional_rank_probe_report.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True);return B,Q,data,mons,P,out

if __name__=='__main__':run()
