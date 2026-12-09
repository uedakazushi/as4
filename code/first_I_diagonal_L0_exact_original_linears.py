"""Positive rational original PL membership at n=8,t=3.

600s/2GiB,1365x1665 original source and <=1365 square Dixon solve.
Finite pivots only select a subsystem. All1365 rational rows are replayed.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat,nmod_mat
from first_I_reflected_regular_points import ROOT,archive


def rational_source(n=8,t=3,conditional=False):
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');names=tuple('v'+str(j)for j in range(12));old=fmpq_mpoly_ctx.get(names+('x','y','t'));B=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9))if conditional else names);v=B.gens();zero=B.constant(0)
    def coefficient(text):
        dd={}
        for mon,c in fmpq_mpoly(text,old).to_dict().items():
            key=tuple(map(int,mon[:12]));dd[key]=dd.get(key,fmpq(0))+c*n**int(mon[12]+mon[13])*t**int(mon[14])
        return dd
    L=[]
    for row in D['linear_rows']:
        L.append([sum(coefficient(text).values(),fmpq(0))for text in row])
    if conditional:
        G=[[fmpq(0)]*3 for _ in range(12)];G[0][0]=fmpq(-1,2);G[2][0]=fmpq(n,2);G[7][0]=fmpq(1,4);G[2][1]=fmpq(3,2);G[10][2]=1;assert all(sum(L[i][k]*G[k][j]for k in range(12))==int(i==j)for i in range(3)for j in range(3));free=[0,1,3,4,5,6,8,9,11];images=[sum(((int(i==j)-sum(G[i][k]*L[k][j]for k in range(3)))*v[a]for a,j in enumerate(free)),zero)for i in range(12)]
    else:images=v
    def evaluate(text):
        out=zero
        for mon,c in coefficient(text).items():
            value=B.constant(c)
            for j,e in enumerate(mon):
                if e:value*=images[j]**e
            out+=value
        return out
    C=[[zero]*12 for _ in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        a=sum((evaluate(text)*x for text,x in zip(row,images)),zero);C[i][j]=a;C[j][i]=-a
    @functools.cache
    def pf(ix):
        if not ix:return B.constant(1)
        a=sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero);assert len(a.to_dict())<=100000;return a
    Q=[evaluate(text)for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]];raw=[q*v[i]*v[j]for q in Q for i in range(len(v))for j in range(i,len(v))]+[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)));targets=[P*sum((c*x for c,x in zip(row,images)),zero)for row in L];mons=[tuple(w.count(j)for j in range(len(v)))for w in itertools.combinations_with_replacement(range(len(v)),4)];return B,Q,raw,mons,P,targets


def pivots(A):
    R,r=A.rref();return[next(j for j in range(A.ncols())if R[i,j])for i in range(r)]


def run():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,Q,raw,mons,P,targets=rational_source();dd=[q.to_dict()for q in raw];td=[q.to_dict()for q in targets];p=1009
    def mod(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p if c else 0
    M=nmod_mat([[mod(q.get(m,0))for q in dd]for m in mons],p);cols=pivots(M);rows=pivots(nmod_mat([[M[i,j]for i in range(M.nrows())]for j in cols],p));assert len(cols)==len(rows)==1122;print('L0_ORIGINAL_QQ_SOLVE',len(rows),'source_seconds',time.monotonic()-start,flush=True);A=fmpq_mat([[dd[j].get(mons[i],0)for j in cols]for i in rows]);T=fmpq_mat([[q.get(mons[i],0)for q in td]for i in rows]);Y=A.solve(T,algorithm='dixon');assert A*Y==T;print('L0_ORIGINAL_QQ_DIXON_DONE',time.monotonic()-start,flush=True)
    AA=fmpq_mat([[dd[j].get(m,0)for j in cols]for m in mons]);TT=fmpq_mat([[q.get(m,0)for q in td]for m in mons]);assert AA*Y==TT,'selected rational solution fails original rows';changed=TT+fmpq_mat([[int(i==0 and j==0)for j in range(3)]for i in range(len(mons))]);assert AA*Y!=changed;out={'status':'EXACT_QQ_ALL_ORIGINAL_1365_ROWS_PL_MEMBERSHIP','n':8,'t':3,'coefficient_ring':'QQ','source_columns':cols,'pivot_rows':rows,'Y':[[str(Y[i,j])for j in range(3)]for i in range(Y.nrows())],'all_original_rows':1365,'actual_changed_original_target_coefficient_rejected':True,'source_count':1665,'selection_prime':1009,'seconds':time.monotonic()-start,'no_rank_upper_bound_or_AS_claim':True};(ROOT/'work/first_I_diagonal_L0_exact_original_linears.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True);signal.alarm(0);return out

if __name__=='__main__':run()
