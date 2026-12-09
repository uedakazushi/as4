"""Exact twoL commutative coefficient quotient and P-module border at T2.

600s whole,120s/degree,2GiB;C3 blocks and scalar matrices<=2m cells.
NF2 coordsdegree<=1/40000bits.Only L0,L2 imposed;L1 is retained.
Finite shadow selects pivots;all original field relations are checked overQQ.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
from first_I_diagonal_n_zero_T2_coefficient_source import construct
from first_I_diagonal_L0_exact_original_linears import pivots
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=construct(True);B=src['B'];u=B.gens()[:10];g=fmpq_poly([-2,0,1]);zero=fmpq_poly([]);one=fmpq_poly([1]);p=103;s0=38;weights=src['weights_mod3'];basis={};normal_base={};shadow_base={};projection={};shadow={};proofs=[];reports=[]
    mul=lambda a,b:a*b%g
    def mod(q):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(s0,j,p)for j,c in enumerate(q.coeffs()))%p
    def weight(m):return sum(a*b for a,b in zip(m,weights))%3
    def lift_solve(M,T):
        n=len(M);m=len(T[0]);assert(2*n)**2<=2000000 and 2*n*m<=2000000;A=fmpq_mat(2*n,2*n);R=fmpq_mat(2*n,m)
        for i,row in enumerate(M):
            for j,q in enumerate(row):A[2*i,2*j]=q[0];A[2*i,2*j+1]=2*q[1];A[2*i+1,2*j]=q[1];A[2*i+1,2*j+1]=q[0]
            for j,q in enumerate(T[i]):R[2*i,j]=q[0];R[2*i+1,j]=q[1]
        Y=A.solve(R,algorithm='dixon');assert A*Y==R;return [[fmpq_poly([Y[2*i,j],Y[2*i+1,j]])for j in range(m)]for i in range(n)]
    def check_product(A,Y,T):
        n=len(A);k=len(Y);m=len(Y[0]);assert n*k<=2000000 and k*m<=2000000;a0=fmpq_mat([[q[0]for q in row]for row in A]);a1=fmpq_mat([[q[1]for q in row]for row in A]);b0=fmpq_mat([[q[0]for q in row]for row in Y]);b1=fmpq_mat([[q[1]for q in row]for row in Y]);t0=fmpq_mat([[q[0]for q in row]for row in T]);t1=fmpq_mat([[q[1]for q in row]for row in T]);assert a0*b0+2*a1*b1==t0 and a0*b1+a1*b0==t1
    def project(rows,rows_p,labels,d):
        width=len(labels);cw=[weight(m)for m in labels];groups=[[]for _ in range(3)]
        for i,row in enumerate(rows):
            ws={cw[j]for j,c in row.items()if c}
            if not ws:assert not any(rows_p[i].values());continue
            assert len(ws)==1;w=next(iter(ws));assert all(cw[j]==w for j,c in rows_p[i].items()if c);groups[w].append(i)
        blocks=[];allfree=[]
        for w in range(3):
            rr=groups[w];cc=[j for j,c in enumerate(cw)if c==w];assert len(rr)*len(cc)<=2000000;MP=nmod_mat([[rows_p[i].get(j,0)for j in cc]for i in rr],p);pc=pivots(MP);rank=len(pc);chosen=pivots(nmod_mat([[MP[i,j]for i in range(len(rr))]for j in pc],p));free=[j for j in range(len(cc))if j not in pc];A=[[rows[rr[i]].get(cc[j],zero)for j in pc]for i in chosen];T=[[-rows[rr[i]].get(cc[j],zero)for j in free]for i in chosen];Y=lift_solve(A,T);where={j:i for i,j in enumerate(free)};pivotwhere={j:i for i,j in enumerate(pc)};NF=[[one if k==where[j]else zero for k in range(len(free))]if j in where else Y[pivotwhere[j]]for j in range(len(cc))];allA=[[rows[i].get(j,zero)for j in cc]for i in rr];check_product(allA,NF,[[zero]*len(free)for i in rr]);RP,r=MP.rref();assert r==rank;NP=[[int(k==where[j])for k in range(len(free))]if j in where else[-int(RP[pivotwhere[j],k])%p for k in free]for j in range(len(cc))];blocks.append({'weight':w,'source_rows':rr,'columns':cc,'pivot_source_rows':[rr[i]for i in chosen],'pivot_columns':[cc[j]for j in pc],'free_columns':[cc[j]for j in free],'NF':NF,'NP':NP});allfree.extend(cc[j]for j in free)
        allfree.sort();loc={j:i for i,j in enumerate(allfree)};NF=[[zero]*len(allfree)for _ in labels];NP=[[0]*len(allfree)for _ in labels]
        for block in blocks:
            for a,j in enumerate(block['columns']):
                for b,k in enumerate(block['free_columns']):NF[j][loc[k]]=block['NF'][a][b];NP[j][loc[k]]=block['NP'][a][b]
        maxbits=max((max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())for row in NF for q in row for c in q.coeffs()),default=0);assert maxbits<=40000;proofs.append({'degree':d,'width':width,'quotient_dimension':len(allfree),'max_coefficient_bits':maxbits,'blocks':[{k:v for k,v in block.items()if k not in['NF','NP']}for block in blocks],'all_field_original_products_zero':True,'NF':[[list(map(str,q.coeffs()))for q in row]for row in NF]});return allfree,NF,NP
    for d in[2,3,4]:
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));mons=src['monomials'](d);where={m:i for i,m in enumerate(mons)};polys=src['Q']if d==2 else([q*x for q in src['Q']for x in u]if d==3 else src['raw']);dd=[src['coeffs'](q)for q in polys];rows=[{where[m]:q for m,q in a.items()}for a in dd];rows_p=[{j:mod(q)for j,q in row.items()if mod(q)}for row in rows];free,NF,NP=project(rows,rows_p,mons,d);basis[d]=[mons[j]for j in free];normal_base[d]={m:NF[j]for j,m in enumerate(mons)};shadow_base[d]={m:NP[j]for j,m in enumerate(mons)};reports.append({'degree':d,'dimension':len(free)});print('T2_TWO_L_EXACT_QUOTIENT',d,len(free),'seconds',time.monotonic()-start,flush=True)
    def plus(m,j):return tuple(a+int(i==j)for i,a in enumerate(m))
    @functools.cache
    def NF(d,m):
        if d<=4:return normal_base[d][m]
        j=next(i for i,a in enumerate(m)if a);q=list(m);q[j]-=1;old=NF(d-1,tuple(q));return[sum((mul(c,projection[d][10*h+j][k])for h,c in enumerate(old)if c),zero)%g for k in range(len(basis[d]))]
    @functools.cache
    def FP(d,m):
        if d<=4:return shadow_base[d][m]
        j=next(i for i,a in enumerate(m)if a);q=list(m);q[j]-=1;old=FP(d-1,tuple(q));return[sum(c*shadow[d][10*h+j][k]for h,c in enumerate(old))%p for k in range(len(basis[d]))]
    for d in[5,6]:
        assert time.monotonic()-start<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));labels=[plus(m,j)for m in basis[d-1]for j in range(10)];rows=[];rows_p=[]
        for m in basis[d-2]:
            for i,j in itertools.combinations(range(10),2):
                a,b=NF(d-1,plus(m,i)),NF(d-1,plus(m,j));ap,bp=FP(d-1,plus(m,i)),FP(d-1,plus(m,j));row={};rp={}
                for h,c in enumerate(a):
                    if c:row[10*h+j]=(row.get(10*h+j,zero)+c)%g
                for h,c in enumerate(b):
                    if c:row[10*h+i]=(row.get(10*h+i,zero)-c)%g
                for h,c in enumerate(ap):
                    if c:rp[10*h+j]=(rp.get(10*h+j,0)+c)%p
                for h,c in enumerate(bp):
                    if c:rp[10*h+i]=(rp.get(10*h+i,0)-c)%p
                rows.append({j:c for j,c in row.items()if c});rows_p.append({j:c for j,c in rp.items()if c})
        free,NN,PP=project(rows,rows_p,labels,d);projection[d]=NN;shadow[d]=PP;basis[d]=[labels[j]for j in free];assert len(set(basis[d]))==len(free);reports.append({'degree':d,'dimension':len(free)});print('T2_TWO_L_EXACT_QUOTIENT',d,len(free),'seconds',time.monotonic()-start,flush=True)
    def polynormal(q,d,fp=False):
        ans=[0 if fp else zero]*len(basis[d])
        for m,c in src['coeffs'](q).items():
            nn=FP(d,m)if fp else NF(d,m)
            for k,z in enumerate(nn):
                if z:ans[k]=(ans[k]+mod(c)*z)%p if fp else(ans[k]+mul(c,z))%g
        return ans
    def span(M,T,MP):
        chosen=pivots(nmod_mat(list(map(list,zip(*MP))),p));n=len(M[0]);assert len(chosen)==n;Y=lift_solve([M[j]for j in chosen],[T[j]for j in chosen]);check_product(M,Y,T);return chosen,Y
    signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));qmons=src['monomials'](2);monpoly=lambda m:functools.reduce(lambda a,b:a*b,(u[j]**e for j,e in enumerate(m)if e),B.constant(1));P=src['P'];Qvectors=[polynormal(P*monpoly(m),5)for m in qmons];Qfinite=[polynormal(P*monpoly(m),5,True)for m in qmons];MP=list(map(list,zip(*Qfinite)));ix=pivots(nmod_mat(MP,p));assert len(ix)==14;V=[[Qvectors[j][k]for j in ix]for k in range(len(basis[5]))];T=list(map(list,zip(*Qvectors)));vp=[[Qfinite[j][k]for j in ix]for k in range(len(basis[5]))];rows0,Y2=span(V,T,vp);cmons=src['monomials'](3);Cvectors=[polynormal(P*monpoly(m),6)for m in cmons];CT=list(map(list,zip(*Cvectors)));found=None
    for lam in[1,2,3]:
        gamma=u[9]+lam*u[1];gv=[polynormal(P*gamma*monpoly(qmons[j]),6)for j in ix];gf=[polynormal(P*gamma*monpoly(qmons[j]),6,True)for j in ix];G=list(map(list,zip(*gv)));GP=list(map(list,zip(*gf)))
        if nmod_mat(GP,p).rank()!=14:continue
        rows1,Y3=span(G,CT,GP);found={'gamma':'u9+'+str(lam)+'u1','lambda':lam,'cubic_positive_weights':[[list(map(str,q.coeffs()))for q in row]for row in Y3],'cubic_pivot_rows':rows1};break
    assert found is not None,'declared3gamma choices do not give a positive14-module closure';out={'status':'EXACT_TWO_L_ORIGINAL_PUNIT_LENGTH_UPPER14_AT_n0_T2','field':'QQ[s]/(s^2-2)','graded_reports':reports,'all_positive_graded_quotient_proofs':proofs,'P_quadratic_basis_monomials':[qmons[j]for j in ix],'all_quadratic_monomials':qmons,'P_quadratic_positive_weights':[[list(map(str,q.coeffs()))for q in row]for row in Y2],'all_cubic_monomials':cmons,'P_cubic_border':found,'length_upper_bound':14,'L1_not_imposed':True,'seconds':time.monotonic()-start};signal.alarm(0);(ROOT/'work/first_I_diagonal_n_zero_T2_Punit_border.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_T2_EXACT_PUNIT_LENGTH_UPPER14','seconds',out['seconds'],flush=True);return out

if __name__=='__main__':run()
