"""Positive rational graded-border quotient and P-localization at (0,1).

600s/2GiB; degrees2..5,512 quotient words,2m cells per stage.
Finite pivots guide QQ solves; every source row is multiplied back over QQ.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,nmod_mat
from first_I_diagonal_L0_exact_original_linears import rational_source,pivots
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,Q,raw,mons4,P,_=rational_source(0,1,conditional=True);u=B.gens();p=1009;basis={};normal={};projection={};proofs=[]
    def monomials(d):return[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),d)]
    def mod(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p if c else 0
    def project(rows,width,d):
        assert len(rows)*width<=2000000;A=fmpq_mat(rows);AM=nmod_mat([[mod(c)for c in row]for row in rows],p);cols=pivots(AM);chosen=pivots(nmod_mat([[AM[i,j]for i in range(AM.nrows())]for j in cols],p));assert len(cols)==len(chosen);free=[j for j in range(width)if j not in cols];assert len(free)<=512;M=fmpq_mat([[rows[i][j]for j in cols]for i in chosen]);T=fmpq_mat([[-rows[i][j]for j in free]for i in chosen]);Y=M.solve(T,algorithm='dixon');assert M*Y==T;where={j:k for k,j in enumerate(free)};pc={j:k for k,j in enumerate(cols)};NF=fmpq_mat([[int(k==where[j])for k in range(len(free))]if j in where else[Y[pc[j],k]for k in range(len(free))]for j in range(width)]);assert A*NF==fmpq_mat(len(rows),len(free)),'QQ rank greater than guide rank';proofs.append({'degree':d,'width':width,'source_rows':len(rows),'pivot_source_rows':chosen,'pivot_columns':cols,'free_columns':free,'NF':[[str(NF[i,j])for j in range(NF.ncols())]for i in range(NF.nrows())]});print('N0_T1_QQ_BORDER',d,len(free),'seconds',time.monotonic()-start,flush=True);return free,[[NF[i,j]for j in range(NF.ncols())]for i in range(NF.nrows())]
    for d in[2,3,4]:
        mons=monomials(d);src=Q if d==2 else([q*x for q in Q for x in u]if d==3 else raw);dd=[q.to_dict()for q in src];free,nf=project([[q.get(m,0)for m in mons]for q in dd],len(mons),d);basis[d]=[mons[j]for j in free];normal[d]={m:nf[j]for j,m in enumerate(mons)}
    def plus(m,j):return tuple(a+int(k==j)for k,a in enumerate(m))
    @functools.cache
    def NF(d,m):
        if d<=4:return normal[d][m]
        j=next(i for i,c in enumerate(m)if c);q=list(m);q[j]-=1;old=NF(d-1,tuple(q));return[sum((c*projection[d][9*h+j][k]for h,c in enumerate(old)),fmpq(0))for k in range(len(basis[d]))]
    d=5;width=9*len(basis[d-1]);rows=[]
    for m in basis[d-2]:
        for i,j in itertools.combinations(range(9),2):
            a,b=NF(d-1,plus(m,i)),NF(d-1,plus(m,j));v=[fmpq(0)]*width
            for h,c in enumerate(a):v[9*h+j]+=c
            for h,c in enumerate(b):v[9*h+i]-=c
            rows.append(v)
    free,nf=project(rows,width,d);projection[d]=nf;labels=[plus(m,j)for m in basis[d-1]for j in range(9)];basis[d]=[labels[k]for k in free];assert len(set(basis[d]))==len(free)
    def polyNF(poly,d):return[sum((c*NF(d,m)[k]for m,c in poly.to_dict().items()),fmpq(0))for k in range(len(basis[d]))]
    # P*R1 has rank6; choose an actual coordinate basis in degree4.
    V=[polyNF(P*x,4)for x in u];cols=pivots(nmod_mat([[mod(c)for c in row]for row in V],p));ix=pivots(nmod_mat([[mod(row[j])for row in V]for j in cols],p));assert len(ix)==6
    # gamma=u8. Show every P*u_i*u_j belongs to span(gamma*P*u_k).
    gamma=u[8];dd=[polyNF(gamma*P*u[i],5)for i in ix];finite=nmod_mat([[mod(c)for c in row]for row in dd],p);rr=pivots(finite);assert len(rr)==6;A=fmpq_mat([[row[j]for row in dd]for j in rr]);pairs=list(itertools.combinations_with_replacement(range(9),2));tv=[polyNF(P*u[i]*u[j],5)for i,j in pairs];T=fmpq_mat([[row[j]for row in tv]for j in rr]);Y=A.solve(T,algorithm='dixon');assert fmpq_mat(dd).transpose()*Y==fmpq_mat(tv).transpose();print('N0_T1_QQ_P_BORDER_RANK6_CLOSED',time.monotonic()-start,flush=True)
    # Also P*all nine linear coordinates is the selected6-span.
    rr4=pivots(nmod_mat([[mod(c)for c in V[i]]for i in ix],p));A4=fmpq_mat([[V[i][j]for i in ix]for j in rr4]);Y4=A4.solve(fmpq_mat([[row[j]for row in V]for j in rr4]),algorithm='dixon');assert fmpq_mat([V[i]for i in ix]).transpose()*Y4==fmpq_mat(V).transpose()
    out={'status':'EXACT_QQ_CONDITIONAL_GRADED_BORDER_P_MODULE_GENERATED_BY_SIX','n':0,'t':1,'coefficient_ring':'QQ','basis':{str(d):basis[d]for d in basis},'graded_proofs':proofs,'P_linear_basis_indices':ix,'gamma_index':8,'P_linear_weights':[[str(Y4[i,j])for j in range(Y4.ncols())]for i in range(6)],'P_quadratic_pairs':pairs,'P_quadratic_weights':[[str(Y[i,j])for j in range(Y.ncols())]for i in range(6)],'seconds':time.monotonic()-start,'no_AS_claim':True};(ROOT/'work/first_I_diagonal_n0_t1_exact_border_algebra.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True);signal.alarm(0);return out

if __name__=='__main__':run()
