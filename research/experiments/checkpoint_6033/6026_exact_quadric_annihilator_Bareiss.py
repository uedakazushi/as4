from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));zero=ctx.constant(0);one=ctx.constant(1);raw=json.load(open('work/6017_quadric_monomial_rows.json'));A=[[fmpq_mpoly(s,ctx)for s in row]for row in raw['source_quadrics_parameter_rows']];selected=json.load(open('work/6024_small_quadric_lifts_Bareiss_verified.json'))['selected_original_monomial_rows'];free=[i for i in range(45)if i not in selected];n=15;nt=30;M=[[row[r]for r in selected+free]for row in A];perm=list(range(n));previous=one

def exact(a,b):
 assert b;q=a//b;assert q*b==a;return q
for k in range(n-1):
 choices=[((len(M[i][j]),int(M[i][j].total_degree())),i,j)for i in range(k,n)for j in range(k,n)if M[i][j]];_,r,c=min(choices)
 if r!=k:M[k],M[r]=M[r],M[k]
 if c!=k:
  for row in M:row[k],row[c]=row[c],row[k]
  perm[k],perm[c]=perm[c],perm[k]
 pivot=M[k][k]
 for i in range(k+1,n):
  factor=M[i][k]
  for j in range(k+1,n+nt):M[i][j]=exact(pivot*M[i][j]-factor*M[k][j],previous)
  M[i][k]=zero
 previous=pivot
 print('EXACT_Q_ANNIHILATOR_BAREISS_STEP',k,time.monotonic()-st,flush=True)
D=M[-1][n-1];assert D;vectors=[];records=[]
for t,r in enumerate(free):
 xx=[zero]*n
 for i in range(n-1,-1,-1):xx[i]=exact(D*M[i][n+t]-sum((M[i][j]*xx[j]for j in range(i+1,n)),zero),M[i][i])
 numer=[zero]*n
 for i,j in enumerate(perm):numer[j]=xx[i]
 g=D
 for p in numer:g=g.gcd(p)
 den=exact(D,g);numer=[exact(p,g)for p in numer];vec=[zero]*45;vec[r]=den
 for j,h in enumerate(selected):vec[h]=-numer[j]
 assert all(not vec[h]for h in free if h!=r)
 for j,row in enumerate(A):assert not sum((a*b for a,b in zip(vec,row)),zero),('ANNIHILATION_FAILURE',t,j)
 vectors.append(vec);records.append({'free_monomial_component':r,'free_diagonal':str(den),'parameter_degrees':[max(int(p.degrees()[i])for p in vec if p)for i in range(2)],'terms':sum(len(p)for p in vec)})
# Free diagonal is nonzero, hence independence overQQ(k,tau) needs no specialization.
assert len(vectors)==30 and all(v[r]for v,r in zip(vectors,free));report={'status':'PASS_CHARACTERISTIC_ZERO_COMPLETE_30_QUADRIC_ANNIHILATORS_ALL45_COMPONENTS','scope':'QQ(k,tau); sourceA rank15 by nonzero selected determinant; independentL30 by nonzero free diagonal; allL*A=0 => imA=kerL.','source_rank':15,'selected_monomial_components':selected,'free_monomial_components':free,'all_coefficient_products_checked':450,'records':records,'annihilator_coefficient_columns':[[str(p)for p in vec]for vec in vectors],'source_selected_determinant':str(D),'seconds':time.monotonic()-st};Path('work/6026_exact_quadric_annihilator_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'profiles',[(r['parameter_degrees'],r['terms'])for r in records],'seconds',report['seconds'],flush=True)
