#!/usr/bin/env python3
"""Exact F9 seed at the unramified cubic prime q=1 mod3.

F9=F3[i]/(i^2+1),finite source/rank/PBW discovery,120s/2GiB.
"""
import itertools,json,resource,signal,time
from functools import lru_cache
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


class F9:
    p=3;zero=0;one=1;ii=3
    def add(self,a,b):return((a%3+b%3)%3)+3*((a//3+b//3)%3)
    def neg(self,a):return(-a%3)+3*(-(a//3)%3)
    def sub(self,a,b):return self.add(a,self.neg(b))
    def mul(self,a,b):
        x,y=a%3,a//3;u,v=b%3,b//3;return((x*u-y*v)%3)+3*((x*v+y*u)%3)
    def inv(self,a):
        assert a;x,y=a%3,a//3;n=(x*x+y*y)%3;iv=pow(n,-1,3);return((x*iv)%3)+3*((-y*iv)%3)
    def scalar(self,q):q=fmpq(q);return int(q.numerator)%3*pow(int(q.denominator)%3,-1,3)%3
    def rref(self,rows):
        A=[row[:]for row in rows];nr=len(A);nc=len(A[0]);rank=0;piv=[]
        for j in range(nc):
            at=next((i for i in range(rank,nr)if A[i][j]),None)
            if at is None:continue
            A[rank],A[at]=A[at],A[rank];iv=self.inv(A[rank][j]);A[rank]=[self.mul(c,iv)for c in A[rank]]
            for i in range(nr):
                if i!=rank and A[i][j]:c=A[i][j];A[i]=[self.sub(a,self.mul(c,b))for a,b in zip(A[i],A[rank])]
            piv.append(j);rank+=1
            if rank==nr:break
        return A,rank,piv
    def matmul(self,A,B):
        out=[[0]*len(B[0])for r in A]
        for i,row in enumerate(A):
            for k,c in enumerate(row):
                if c:
                    for j,v in enumerate(B[k]):out[i][j]=self.add(out[i][j],self.mul(c,v))
        return out


def pbw(F,R,M,order):
    transformed=[]
    for row in R:
        out=[0]*16
        for k,c in enumerate(row):
            if c:
                a,b=divmod(k,4)
                for i,j in itertools.product(range(4),repeat=2):out[4*i+j]=F.add(out[4*i+j],F.mul(c,F.mul(M[a][i],M[b][j])))
        transformed.append(out)
    weights={a:i for i,a in enumerate(order)};words=sorted(itertools.product(range(4),repeat=2),key=lambda w:tuple(weights[a]for a in w),reverse=True)
    A,rank,piv=F.rref([[row[4*a+b]for a,b in words]for row in transformed]);assert rank==6
    wanted={(a,b)for a,b in itertools.product(range(4),repeat=2)if weights[a]>weights[b]};heads=[words[j]for j in piv]
    if set(heads)!=wanted:return None
    rules={words[j]:{words[k]:F.neg(A[i][k])for k in range(16)if k!=j and A[i][k]}for i,j in enumerate(piv)}
    def add(out,w,c):
        v=F.add(out.get(w,0),c)
        if v:out[w]=v
        else:out.pop(w,None)
    @lru_cache(None)
    def normal(w):
        at=next((i for i in range(len(w)-1)if w[i:i+2]in rules),None)
        if at is None:return{w:1}
        out={}
        for tail,c in rules[w[at:at+2]].items():
            for word,b in normal(w[:at]+tail+w[at+2:]).items():add(out,word,F.mul(c,b))
        return out
    def branch(w,at):
        out={}
        for tail,c in rules[w[at:at+2]].items():
            for word,b in normal(w[:at]+tail+w[at+2:]).items():add(out,word,F.mul(c,b))
        return out
    overlaps=[]
    for w in itertools.product(range(4),repeat=3):
        if w[:2]in rules and w[1:]in rules:
            if branch(w,0)!=branch(w,1):return None
            overlaps.append(list(w))
    assert len(overlaps)==4
    return {'order':list(order),'matrix':M,'rules':[{'head':list(head),'tail':[[list(w),c]for w,c in sorted(row.items())]}for head,row in sorted(rules.items())],'overlaps':overlaps}


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_F9_seed';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();F=F9();coords=json.loads((ROOT/'work/first_I_simple_tau2_cubic_integral/report.json').read_text());values=[]
    assert sum(coords['q_minpoly'])%3==0 and (3-564+811)%3!=0
    for row in coords['coordinates']:
        cs=[F.scalar(c)for c in row];values.append(sum(cs[:3])%3+3*(sum(cs[3:])%3))
    family=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qc=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1];C=[[0]*12 for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):
        value=0
        for k,text in enumerate(row):
            for m,c in fmpq_mpoly(text,qc).to_dict().items():
                exponent=int(m[2])+b[k]+fw[i]+fw[j];assert exponent%2==0;value=F.add(value,F.mul(F.scalar(c)*pow(2,exponent//2,3)%3,values[k]))
        C[i][j]=value;C[j][i]=F.neg(value)
    frame=[[0]*16 for i in range(12)];specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,1),(13,1),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,2),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,2),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2)),(6,1),(9,1)]]
    for i,row in enumerate(specs):
        for j,c in row:frame[i][j]=F.scalar(c)
    gw=[0,1,0,1]
    for i,(a,bb)in enumerate(itertools.combinations(range(4),2),6):frame[i][4*a+bb]=F.mul(3,pow(2,(gw[a]+gw[bb]-fw[i])//2,3));frame[i][4*bb+a]=F.neg(frame[i][4*a+bb])
    W=F.matmul(F.matmul(list(map(list,zip(*frame))),C),frame);RR,rank,piv=F.rref(W);relations=RR[:rank];symrank=F.rref(C[:6])[1]
    flat13=F.rref([[W[4*a+u//16][u%16]for u in range(64)]for a in range(4)])[1];flat31=F.rref([[W[u//4][4*(u%4)+a]for a in range(4)]for u in range(64)])[1]
    identity=[[int(i==j)for j in range(4)]for i in range(4)];adapted=[[1,0,0,0],[0,0,1,1],[0,0,F.add(2,3),F.sub(2,3)],[0,1,0,0]];found=None
    if rank==6:
        for M in[identity,adapted]:
            for order in itertools.permutations(range(4)):
                q=pbw(F,relations,M,order)
                if q is not None:found=q;break
            if found is not None:break
    report={'status':'EXACT_F9_ARITHMETIC_SEED_DISCOVERY','q_residue':1,'i':'F9 generator i^2+1=0','top':values,'tensor_flattening_ranks':[flat13,rank,flat31],'commutator_dimension':rank-symrank,'actual_relations':relations,'PBW':found,'seconds':time.monotonic()-begin,'limits':['Only a positive complete PBW/Frobenius seed and a flat quadratic-dual lift can prove AS in characteristiczero.','Failure of these48 orders is not NON-AS.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'ranks',report['tensor_flattening_ranks'],'c',report['commutator_dimension'],'PBW',found is not None,'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
