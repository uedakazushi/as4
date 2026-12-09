"""Actual original/twoL coefficient source over QQ[s]/(s^2-2),n=0.

120s/2GiB,parameterdegree<=1,100000terms/poly/40000bits.The twoL mode
imposes ONLY L0,L2,never the failed L1;its necessity is proved separately.
"""
import functools,itertools,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
from first_I_reflected_regular_points import archive


def construct(twoL=False):
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));nv=10 if twoL else 12;B=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(nv))+('s',));*u,s=B.gens();zero=B.constant(0);one=B.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json')
    def red(q):
        out={}
        for m,c in q.to_dict().items():a=list(map(int,m));e=a[-1];a[-1]%=2;key=tuple(a);out[key]=out.get(key,fmpq(0))+c*2**(e//2)
        p=B.from_dict(out);assert len(out)<=100000 and all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in out.values());return p
    par=lambda text:red(fmpq_mpoly(text,pc).compose(zero,zero,s));L=[[par(c)for c in row]for row in D['linear_rows']]
    if twoL:
        G=[[zero]*2 for _ in range(12)];G[0][0]=-one/2;G[7][0]=one/4;G[10][1]=one;which=[0,2];assert all(red(sum((L[i][k]*G[k][b]for k in range(12)),zero))==int(a==b)for a,i in enumerate(which)for b in range(2));free=[0,1,2,3,4,5,6,8,9,11];images=[red(sum(((int(i==j)-sum((G[i][a]*L[k][j]for a,k in enumerate(which)),zero))*u[b]for b,j in enumerate(free)),zero))for i in range(12)];assert all(not red(sum((c*v for c,v in zip(L[k],images)),zero))for k in which);assert red(images[0]+2*images[7])==u[0];assert all(images[k]==u[j]for j,k in enumerate(free)if j)
    else:images=u
    C=[[zero]*12 for _ in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=red(sum((par(c)*v for c,v in zip(row,images)),zero));C[j][i]=-C[i][j]
    @functools.cache
    def pf(ix):
        if not ix:return one
        return red(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero))
    Q=[red(fmpq_mpoly(text,old).compose(*(list(images)+[zero,zero,s])))for text in qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]];Pf=[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)));targets=[red(P*sum((c*v for c,v in zip(row,images)),zero))for row in L];raw=[red(q*u[i]*u[j])for q in Q for i in range(nv)for j in range(i,nv)]+Pf;mons=lambda d:[tuple(w.count(j)for j in range(nv))for w in itertools.combinations_with_replacement(range(nv),d)]
    def coeffs(q):
        dd={}
        for m,c in q.to_dict().items():dd.setdefault(tuple(map(int,m[:nv])),[fmpq(0),fmpq(0)])[int(m[nv])]+=c
        return {m:fmpq_poly(a)for m,a in dd.items()if any(a)}
    signal.alarm(0);return {'B':B,'Q':Q,'Pf':Pf,'P':P,'raw':raw,'targets':targets,'images':images,'L':L,'monomials':mons,'coeffs':coeffs,'parameter_reduction':red,'variable_count':nv,'weights_mod3':[0,2,2,1,0,1,1,2,2,0]if twoL else[0,2,2,1,0,1,1,0,2,2,1,0]}
