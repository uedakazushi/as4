from pathlib import Path
import json,time,itertools,re,math
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
start=time.monotonic();s=json.load(open('work/6086_resonant_curve_four_space.json'));ctx=fmpz_mpoly_ctx.get(tuple('z'+str(i)for i in range(4))+('k',));pc=fmpz_mpoly_ctx.get(('k',));Z=ctx.gens()[:4];Q=[fmpz_mpoly(p,ctx)for p in s['quadrics']];Phi=[fmpz_mpoly(p,ctx)for p in s['Pf33']];P=fmpz_mpoly(s['P'],ctx);txt=Path('work/6086_resonant_four_space_0.txt').read_text();lin=[fmpz_mpoly(re.search(r'^G\['+str(i)+r'\]=(.*)$',txt,re.M).group(1),ctx)for i in[1,2]];assert all(all(sum(e[:4])==1 for e in p.to_dict())for p in lin);source=[q*Z[i]*Z[j]for q in Q for i in range(4)for j in range(i,4)]+Phi;targets=[P*l for l in lin];mons=sorted({tuple(w.count(i)for i in range(4))for w in itertools.combinations_with_replacement(range(4),4)})
def vec(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(tuple(map(int,ex[:4])),{})[(int(ex[4]),)]=int(c)
 return[pc.from_dict(dd.get(m,{}))for m in mons]
V=[vec(p)for p in source];B=[vec(p)for p in targets];prime=1009;at=8;ev=lambda v:[int(p(at))%prime for p in v];order=sorted(range(len(V)),key=lambda j:(max((int(p.degrees()[0])for p in V[j]if p),default=0),sum(len(p)for p in V[j])));AM=nmod_mat([ev(V[j])for j in order],prime);R,rank=AM.rref();AR,rr=AM.transpose().rref();assert rank==rr;assert nmod_mat([ev(v)for v in V+B],prime).rank()==rank,'P_LINEAR_NOT_DEGREE4_MEMBER_AT_CONTROL_POINT';ids=[order[next(j for j in range(len(order))if AR[i,j])]for i in range(rank)];rows=[next(j for j in range(35)if R[i,j])for i in range(rank)];n=rank;M=[[V[j][i]for j in ids]+[b[i]for b in B]for i in rows];perm=list(range(n));previous=pc.constant(1);zero=pc.constant(0);print('NATIVE_FURTHER_LINEAR_BAREISS_START','n',n,'allrows35','targets2',flush=True)
def exact(a,b):
 assert b;q=a//b;assert q*b==a,'BAREISS_INEXACT_DIVISION';return q
for k in range(n-1):
 choices=[((len(M[i][j]),int(M[i][j].degrees()[0])),i,j)for i in range(k,n)for j in range(k,n)if M[i][j]];_,r,c=min(choices)
 if r!=k:M[k],M[r]=M[r],M[k]
 if c!=k:
  for row in M:row[k],row[c]=row[c],row[k]
  perm[k],perm[c]=perm[c],perm[k]
 pivot=M[k][k]
 for i in range(k+1,n):
  factor=M[i][k]
  for j in range(k+1,n+2):M[i][j]=exact(pivot*M[i][j]-factor*M[k][j],previous)
  M[i][k]=zero
 previous=pivot
 if k%5==0:print('NATIVE_FURTHER_LINEAR_BAREISS_PIVOT',k,'degree',int(pivot.degrees()[0]),'seconds',time.monotonic()-start,flush=True)
D=M[-1][n-1];assert D;solutions=[]
for a in range(2):
 xx=[zero]*n
 for i in range(n-1,-1,-1):xx[i]=exact(D*M[i][n+a]-sum((M[i][j]*xx[j]for j in range(i+1,n)),zero),M[i][i])
 N=[zero]*n
 for i,j in enumerate(perm):N[j]=xx[i]
 g=D
 for p in N:g=g.gcd(p)
 den=exact(D,g);num=[exact(p,g)for p in N]
 for i in range(35):assert den*B[a][i]==sum((co*V[j][i]for co,j in zip(num,ids)),zero),('FURTHER_LINEAR_ALL35_COEFFICIENT_FAILURE',a,i)
 solutions.append({'linear_form':str(lin[a]),'denominator':str(den),'source_indices':ids,'source_numerators':list(map(str,num)),'all_degree4_rows_verified':35});print('PASS_NATIVE_FURTHER_P_LINEAR_ALL35',a,'Ddegree',int(den.degrees()[0]),'seconds',time.monotonic()-start,flush=True)
report={'status':'PASS_NATIVE_TWO_FURTHER_P_LINEAR_NECESSITIES_ON_PROVED_FOUR_SPACE','coefficient_field':'QQ(k), tau=(k+1)^2/k','linear_forms':list(map(str,lin)),'identities':solutions,'source_count':len(source),'selected_source_count':n,'control_prime':prime,'control_k':at,'proof':'Each identity D*P*linear=sum N*actualQquadratic/Pf on already-proved4space, all35rows/nativeκcoeffs checked, Dnonzero. HenceoriginalPunitcandidates satisfybothlinears. CASonlysuppliedcandidateforms;nativeidentitiesprovepositiveoriginalmembership.','scope':'Genericcurvefieldonly; allclosed/ASexclusion/planecontainmentnotyetproved.','seconds':time.monotonic()-start};Path('work/6087_native_further_linear_memberships.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
