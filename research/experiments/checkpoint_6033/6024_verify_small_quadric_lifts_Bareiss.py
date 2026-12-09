from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));zero=ctx.constant(0);one=ctx.constant(1);raw=json.load(open('work/6017_quadric_monomial_rows.json'));A=[[fmpq_mpoly(s,ctx)for s in row]for row in raw['source_quadrics_parameter_rows']];proposal=json.load(open('work/6023_small_quadric_QQ_lift_proposals.json'));B=[[fmpq_mpoly(s,ctx)for s in rec['coefficients']]for rec in proposal['records']];n=15;nt=len(B);prime=1009

def ev(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(e[0]),prime)*pow(9,int(e[1]),prime)for e,c in p.to_dict().items())%prime

def score(p):return(len(p),int(p.total_degree())if p else-1)
order=sorted(range(45),key=lambda r:(sum(len(A[j][r])for j in range(15)),sum(score(A[j][r])[1]for j in range(15)),r));R,rank=nmod_mat([[ev(A[j][r])for r in order]for j in range(15)],prime).rref();assert rank==15;selected=[order[next(i for i in range(45)if R[j,i])]for j in range(rank)];M=[[A[j][r]for j in range(15)]+[b[r]for b in B]for r in selected];perm=list(range(15));previous=one

def exact(a,b):
 assert b
 q=a//b
 assert q*b==a,'NONEXACT_BAREISS_DIVISION'
 return q
for k in range(n-1):
 choices=[(score(M[i][j]),i,j)for i in range(k,n)for j in range(k,n)if M[i][j]];assert choices;_,r,c=min(choices)
 if r!=k:M[k],M[r]=M[r],M[k]
 if c!=k:
  for row in M:row[k],row[c]=row[c],row[k]
  perm[k],perm[c]=perm[c],perm[k]
 pivot=M[k][k]
 for i in range(k+1,n):
  factor=M[i][k]
  for j in range(k+1,n+nt):M[i][j]=exact(pivot*M[i][j]-factor*M[k][j],previous)
  M[i][k]=zero
 previous=pivot;terms=sum(len(p)for row in M for p in row);print('BAREISS_STEP',k,'terms',terms,'pivotdegrees',list(map(int,pivot.degrees())),'seconds',time.monotonic()-st,flush=True)
 if time.monotonic()-st>100:raise RuntimeError('BAREISS_TIMEGUARD_NO_CERTIFICATE')
D=M[-1][n-1];assert D;solutions=[]
for t,b in enumerate(B):
 xx=[zero]*n
 for i in range(n-1,-1,-1):xx[i]=exact(D*M[i][n+t]-sum((M[i][j]*xx[j]for j in range(i+1,n)),zero),M[i][i])
 nums=[zero]*n
 for i,j in enumerate(perm):nums[j]=xx[i]
 g=D
 for p in nums:g=g.gcd(p)
 den=exact(D,g);nums=[exact(p,g)for p in nums];failed=[]
 for r in range(45):
  acc=sum((A[j][r]*nums[j]for j in range(n)),zero)-den*b[r]
  if acc:failed.append(r)
 record={'source_proposal_column':proposal['records'][t]['modular_source_column'],'status':'PASS_ALL45_CHARACTERISTIC_ZERO_QUADRIC_IDENTITY'if not failed else'REJECTED_COEFFICIENT_LIFT','all_monomial_rows_checked':45,'failed_rows':failed,'common_denominator':str(den),'source_numerators':list(map(str,nums)),'denominator_degrees':list(map(int,den.degrees())),'quadric':proposal['records'][t]['quadric'],'coefficient_vector':proposal['records'][t]['coefficients']}
 if not failed:
  r=next(r for r in range(45)if r not in selected);changed=b[r]+one;assert sum((A[j][r]*nums[j]for j in range(n)),zero)-den*changed;record['negative_unselected_monomial_change_rejected']=r
 solutions.append(record);print(record['status'],record['source_proposal_column'],'den_degrees',record['denominator_degrees'],'failedrows',failed,'seconds',time.monotonic()-st,flush=True)
report={'status':'ALL_THREE_SMALL_QUADRIC_LIFTS_NATIVE_CHAR0_VALIDATED'if all(not s['failed_rows']for s in solutions)else'PARTIAL_OR_REJECTED_SMALL_QUADRIC_LIFTS','scope':'QQ(k,tau) only; no specialization across cleared-denominator zeros asserted','selected_original_monomial_rows':selected,'original_source_rank_positive_prime':prime,'original_source_rank':15,'records':solutions,'seconds':time.monotonic()-st};Path('work/6024_small_quadric_lifts_Bareiss_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
