from pathlib import Path
import json,time,itertools,sys
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly,nmod_mat
start=time.monotonic();s=json.load(open('work/6110_global_four_space.json'));two=json.load(open('work/6111_global_two_frame.json'));ctx=fmpz_mpoly_ctx.get(('z0','z1','z2','z3','k'));Z=ctx.gens()[:4];Q=[fmpz_mpoly(p,ctx)for p in s['quadrics']];Phi=[fmpz_mpoly(p,ctx)for p in s['Pf33']];P=fmpz_mpoly(s['P'],ctx)
lin=[sum((fmpz_mpoly(c,ctx)*z for c,z in zip(row,Z)),ctx.constant(0))for row in two['primitive_two_linear_rows']]
source=[q*Z[i]*Z[j]for q in Q for i in range(4)for j in range(i,4)]+Phi;targets=[P*l for l in lin];mons=sorted({tuple(w.count(i)for i in range(4))for w in itertools.combinations_with_replacement(range(4),4)})
def vec(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(tuple(map(int,ex[:4])),{})[int(ex[4])]=int(c)
 return[fmpz_poly([dd.get(m,{}).get(e,0)for e in range(max(dd.get(m,{}),default=-1)+1)])for m in mons]
V=[vec(p)for p in source];B=[vec(p)for p in targets];prime=int(sys.argv[2])if len(sys.argv)>2 else 1009;at=int(sys.argv[1])if len(sys.argv)>1 else 8;prefix=sys.argv[3]if len(sys.argv)>3 else 'work/6112_global_two_memberships';ev=lambda v:[int(p(at))%prime for p in v]
order=sorted(range(len(V)),key=lambda j:(max((p.degree()for p in V[j]if p),default=0),sum(p.length()for p in V[j])))
AM=nmod_mat([ev(V[j])for j in order],prime);R,rank=AM.rref();AR,rr=AM.transpose().rref();assert rank==rr;assert nmod_mat([ev(v)for v in V+B],prime).rank()==rank
ids=[order[next(j for j in range(len(order))if AR[i,j])]for i in range(rank)];rows=[next(j for j in range(35)if R[i,j])for i in range(rank)];n=rank
M=[[V[j][i]for j in ids]+[b[i]for b in B]for i in rows];perm=list(range(n));previous=fmpz_poly([1]);zero=fmpz_poly([])
print('GLOBAL_TWO_NATIVE_BAREISS_START','n',n,'allrows35','seconds',time.monotonic()-start,flush=True)
def exact(a,b):
 assert b;q,r=divmod(a,b);assert not r,'INEXACT_NATIVE_BAREISS_DIVISION';return q
for k in range(n-1):
 choices=[((M[i][j].degree(),M[i][j].length()),i,j)for i in range(k,n)for j in range(k,n)if M[i][j]];_,r,c=min(choices)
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
 if k%5==0:print('NATIVE_BAREISS_PIVOT',k,'degree',pivot.degree(),'seconds',time.monotonic()-start,flush=True)
D=M[-1][n-1];assert D;solutions=[]
for a in range(2):
 xx=[zero]*n
 for i in range(n-1,-1,-1):xx[i]=exact(D*M[i][n+a]-sum((M[i][j]*xx[j]for j in range(i+1,n)),zero),M[i][i])
 N=[zero]*n
 for i,j in enumerate(perm):N[j]=xx[i]
 g=D
 for p in N:g=g.gcd(p)
 den=exact(D,g);num=[exact(p,g)for p in N]
 for i in range(35):assert den*B[a][i]==sum((co*V[j][i]for co,j in zip(num,ids)),zero),('GLOBAL_TWO_ALL35_FAILED',a,i)
 solutions.append({'linear_form':str(lin[a]),'denominator_coefficients':list(map(str,den.coeffs())),'source_indices':ids,'source_numerator_coefficients':[list(map(str,p.coeffs()))for p in num],'all35_rows_verified':True})
 print('PASS_NATIVE_GLOBAL_TWO_ALL35',a,'Ddegree',den.degree(),'seconds',time.monotonic()-start,flush=True)
report={'status':'PASS_NATIVE_GLOBAL_TWO_FRAME_P_LINEAR_MEMBERSHIPS_SOURCE456_FIVE_NECESSITY_PENDING','identities':solutions,'source_count':len(source),'selected_source_count':n,'selection_prime':prime,'selection_k':at,'source_unit_scope':s['allowed_units'],'scope':'Both new saturated global two rows have exact integer all35-row source certificates on globalfourspace; denominator zeros still require cover. Original globalfiveL CLOSEDnecessity pending independent456 pipeline.','seconds':time.monotonic()-start}
Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
