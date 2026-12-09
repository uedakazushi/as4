"""Bounded finite guide and exact PBW proof attempts for the two new points.

Three actual invertible bases,24orders each,120s/2GiB.Only exact six
standard leading pairs plus allfour critical triples count as positive.
A failed finite or exact attempt gives no NONAS conclusion.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly
from finite_quadratic_field_tower import PrimeField
from first_I_diagonal_n_zero_T2_new_tensor import construct
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));results=[];p=17;F=PrimeField(p)
    for epsilon in[1,-1]:
        g,th,s,im,v,C,R,W,P=construct(epsilon);zero=fmpq_poly([]);one=fmpq_poly([1]);mul=lambda a,b:(a*b)%g
        def inverse(c):d,a,b=c.xgcd(g);assert d==one;return a%g
        xi=mul(s,im);u=(-s+xi)/2;vv=(-s-xi)/2;det=vv-u;I=[[one if i==j else zero for j in range(4)]for i in range(4)];H=[row[:]for row in I];H[1][1]=one;H[1][2]=one;H[2][1]=u;H[2][2]=vv;HT=[row[:]for row in I];iv=inverse(det);HT[1][1]=mul(vv,iv);HT[1][2]=mul(-u,iv);HT[2][1]=-iv;HT[2][2]=iv;bases=[('identity',I),('nil',H),('nil_inverse_transpose',HT)]
        def ev(q):
            value=0
            for c in reversed(q.coeffs()):value=(value*10+F.scalar(c))%p
            return value
        RR=[[ev(c)for c in row]for row in R];guides=[]
        for label,HH in bases:
            hf=[[ev(c)for c in row]for row in HH];T=[[sum(RR[k][4*i+j]*hf[a][i]*hf[b][j]for i in range(4)for j in range(4))%p for a,b in itertools.product(range(4),repeat=2)]for k in range(6)]
            for perm in itertools.permutations(range(4)):
                words=list(itertools.product(perm,repeat=2));A,rank,piv=F.rref([[row[4*a+b]for a,b in words]for row in T]);desired={(perm[i],perm[j])for i in range(4)for j in range(i+1,4)}
                if rank==6 and{words[j]for j in piv}==desired:guides.append((label,HH,perm,words))
        found=None
        for label,HH,perm,words in guides[:8]:
            T=[[sum((mul(R[k][4*i+j],mul(HH[a][i],HH[b][j]))for i in range(4)for j in range(4)),zero)%g for a,b in words]for k in range(6)];A=[row[:]for row in T];piv=[];r=0
            for j in range(16):
                hit=next((i for i in range(r,6)if A[i][j]),None)
                if hit is None:continue
                A[r],A[hit]=A[hit],A[r];d=inverse(A[r][j]);A[r]=[mul(c,d)for c in A[r]]
                for i in range(6):
                    if i!=r and A[i][j]:c=A[i][j];A[i]=[(a-mul(c,b))%g for a,b in zip(A[i],A[r])]
                piv.append(j);r+=1
                if r==6:break
            desired={(perm[i],perm[j])for i in range(4)for j in range(i+1,4)}
            if r!=6 or{words[j]for j in piv}!=desired:continue
            rules={words[j]:{words[k]:-A[i][k]for k in range(j+1,16)if A[i][k]}for i,j in enumerate(piv)}
            @functools.cache
            def normal(word):
                for j in range(len(word)-1):
                    if word[j:j+2]in rules:
                        out={}
                        for mid,c in rules[word[j:j+2]].items():
                            for w,d in normal(word[:j]+mid+word[j+2:]).items():out[w]=(out.get(w,zero)+mul(c,d))%g
                        return {w:c for w,c in out.items()if c}
                return {word:one}
            critical=[]
            for i,j,k in itertools.combinations(range(4),3):
                a,b,c=perm[i],perm[j],perm[k];left={};right={}
                for w,d in rules[(a,b)].items():
                    for z,e in normal(w+(c,)).items():left[z]=(left.get(z,zero)+mul(d,e))%g
                for w,d in rules[(b,c)].items():
                    for z,e in normal((a,)+w).items():right[z]=(right.get(z,zero)+mul(d,e))%g
                assert all(not(left.get(z,zero)-right.get(z,zero))%g for z in set(left)|set(right));critical.append([a,b,c])
            enc=lambda q:list(map(str,q.coeffs()));found={'status':'EXACT_QUADRATIC_POLYNOMIAL_PBW_AND_ALL_FOUR_CRITICAL_OVERLAPS','epsilon':epsilon,'basis_label':label,'generator_matrix':[[enc(c)for c in row]for row in HH],'order_high_to_low':list(perm),'actual_rules':[{'leading':list(a),'tail':[[list(b),enc(c)]for b,c in row.items()]}for a,row in rules.items()],'all4critical_triples':critical};break
        results.append(found or{'status':'NO_POSITIVE_PBW_WITHIN_DECLARED_BASES_NO_NONAS_INFERENCE','epsilon':epsilon,'finite_standard_leading_guides':len(guides)});print('T2_EXACT_PBW_RESULT',epsilon,results[-1]['status'],'guides',len(guides),'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);out={'status':'BOUNDED_NEW_T2_EXACT_PBW_ATTEMPTS','results':results,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_n_zero_T2_PBW_probe.json').write_text(json.dumps(out,indent=2)+'\n');return out

if __name__=='__main__':run()
