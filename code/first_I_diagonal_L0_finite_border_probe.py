"""Finite graded border diagnostic of the full conditional coefficient source.

At mostdegree7,512 basis words,2m matrix cells per stage,120s/2GiB.
This is a finite-prime coefficient-scheme calculation,not char0 AS proof.
"""
import functools,itertools,json,resource,signal,time
from flint import nmod_mat
from first_I_diagonal_original_boundary_ranks import conditional_source
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p=1009;B,Q,data,mons4,P=conditional_source(p,8,3);u=B.gens();basis={};normal={};projection={};reports=[]
    def monomials(d):return[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),d)]
    def project(rows,width):
        assert len(rows)*width<=2000000;M,r=nmod_mat(rows,p).rref();piv=[next(j for j in range(width)if M[i,j])for i in range(r)];free=[j for j in range(width)if j not in piv];assert len(free)<=512;where={j:i for i,j in enumerate(free)};rowof={j:i for i,j in enumerate(piv)};nf=[]
        for j in range(width):nf.append([int(i==where[j])for i in range(len(free))]if j in where else[-int(M[rowof[j],k])%p for k in free])
        return r,free,nf
    for d in[2,3,4]:
        mons=monomials(d);src=[q.to_dict()for q in Q]if d==2 else([(q*x).to_dict()for q in Q for x in u]if d==3 else data);rows=[[int(q.get(m,0))for m in mons]for q in src];r,free,nf=project(rows,len(mons));basis[d]=[mons[j]for j in free];normal[d]={m:nf[j]for j,m in enumerate(mons)};reports.append({'degree':d,'dimension':len(free),'rank':r,'source_rows':len(rows),'width':len(mons)})
    def plus(m,j):return tuple(a+int(k==j)for k,a in enumerate(m))
    @functools.cache
    def NF(d,m):
        if d<=4:return normal[d][m]
        j=next(i for i,c in enumerate(m)if c);q=list(m);q[j]-=1;old=NF(d-1,tuple(q));return[sum(c*projection[d][9*h+j][k]for h,c in enumerate(old))%p for k in range(len(basis[d]))]
    for d in[5,6,7]:
        width=9*len(basis[d-1]);rows=[]
        for m in basis[d-2]:
            for i,j in itertools.combinations(range(9),2):
                a,b=NF(d-1,plus(m,i)),NF(d-1,plus(m,j));v=[0]*width
                for h,c in enumerate(a):v[9*h+j]=(v[9*h+j]+c)%p
                for h,c in enumerate(b):v[9*h+i]=(v[9*h+i]-c)%p
                rows.append(v)
        r,free,nf=project(rows,width);projection[d]=nf;labels=[plus(m,j)for m in basis[d-1]for j in range(9)];basis[d]=[labels[k]for k in free];assert len(set(basis[d]))==len(free);reports.append({'degree':d,'dimension':len(free),'rank':r,'source_rows':len(rows),'width':width});print('L0_FINITE_BORDER',reports[-1],'seconds',time.monotonic()-start,flush=True)
    gamma=[]
    for d in[4,5,6]:
        for lam in[0,1,2,3]:
            mat=[[ (NF(d+1,plus(m,8))[k]+lam*NF(d+1,plus(m,4))[k])%p for m in basis[d]]for k in range(len(basis[d+1]))];rank=nmod_mat(mat,p).rank();gamma.append({'degree':d,'gamma':'u8+'+str(lam)+'u4','rank':rank,'source_dimension':len(basis[d]),'target_dimension':len(basis[d+1])})
    out={'status':'FINITE_L0_FULL_CONDITIONAL_GRADED_BORDER_DIAGNOSTIC_ONLY','p':p,'n':8,'t':3,'graded_stages':reports,'gamma_ranks':gamma,'seconds':time.monotonic()-start,'no_charzero_rank_upper_bound_or_AS_exhaustion_claim':True};signal.alarm(0);(ROOT/'work/first_I_diagonal_L0_finite_border_report.json').write_text(json.dumps(out,indent=2)+'\n');print('L0_FINITE_BORDER_FINAL',out,flush=True);return B,Q,data,mons4,P,basis,NF,out


if __name__=='__main__':run()
