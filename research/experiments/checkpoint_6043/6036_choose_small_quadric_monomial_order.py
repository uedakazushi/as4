from pathlib import Path
import json,time,itertools,math,random
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));vc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));zero=pc.constant(0);one=pc.constant(1);old=json.load(open('work/6017_quadric_monomial_rows.json'));mons=[tuple(map(int,e))for e in old['monomials']];A=[[fmpq_mpoly(s,pc)for s in row]for row in old['source_quadrics_parameter_rows']];prime=1009

def ev(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(e[0]),prime)*pow(9,int(e[1]),prime)for e,c in p.to_dict().items())%prime
values=[[ev(p)for p in row]for row in A];orders=[]
for seq in[list(range(9)),list(reversed(range(9)))]:
 for j in range(9):orders.append(seq[j:]+seq[:j])
rng=random.Random(6036)
for _ in range(12):seq=list(range(9));rng.shuffle(seq);orders.append(seq)
orders=list(dict.fromkeys(map(tuple,orders)));profiles=[];best=None

def exact(a,b):q=a//b;assert q*b==a;return q
for no,priority in enumerate(orders):
 def key(m):return(sum(m),tuple(-m[j]for j in reversed(priority)))
 order=sorted(range(45),key=lambda r:key(mons[r]),reverse=True);R,rank=nmod_mat([[row[r]for r in order]for row in values],prime).rref();assert rank==15;selected=[order[next(j for j in range(45)if R[i,j])]for i in range(15)];M=[[row[r]for r in selected]+row[:]for row in A];perm=list(range(15));previous=one
 for k in range(14):
  _,r,c=min(((len(M[i][j]),int(M[i][j].total_degree())),i,j)for i in range(k,15)for j in range(k,15)if M[i][j])
  if r!=k:M[k],M[r]=M[r],M[k]
  if c!=k:
   for row in M:row[k],row[c]=row[c],row[k]
   perm[k],perm[c]=perm[c],perm[k]
  pivot=M[k][k]
  for i in range(k+1,15):
   factor=M[i][k]
   for j in range(k+1,60):M[i][j]=exact(pivot*M[i][j]-factor*M[k][j],previous)
   M[i][k]=zero
  previous=pivot
 D=M[14][14];X=[[zero]*45 for _ in range(15)]
 for t in range(45):
  xx=[zero]*15
  for i in range(14,-1,-1):xx[i]=exact(D*M[i][15+t]-sum((M[i][j]*xx[j]for j in range(i+1,15)),zero),M[i][i])
  for i,j in enumerate(perm):X[j][t]=xx[i]
 G=[];lms=[];complexities=[]
 for i,row in enumerate(X):
  assert all(row[r]==(D if i==j else zero)for j,r in enumerate(selected));g=zero
  for p in row:g=g.gcd(p)
  row=[exact(p,g)for p in row];coeff=[c for p in row for c in p.to_dict().values()];den=math.lcm(*(int(c.denominator)for c in coeff));gg=math.gcd(*(abs(int(c*den))for c in coeff));row=[p*den/gg for p in row];l=max((mons[r]for r,p in enumerate(row)if p),key=key);assert l==mons[selected[i]],'ACCIDENTAL_POINT_PIVOT_NOT_GENERIC_LEADING';lms.append(l);G.append(row);complexities.append({'parameter_degrees':[max(int(p.degrees()[v])for p in row if p)for v in range(2)],'parameter_terms':sum(len(p)for p in row),'w_terms':sum(bool(p)for p in row)})
 pairs3=sum(sum(max(x,y)for x,y in zip(a,b))==3 for i,a in enumerate(lms)for b in lms[:i]);terms=sum(c['parameter_terms']for c in complexities);score=(terms*(pairs3+1),max(sum(c['parameter_degrees'])for c in complexities),terms);rec={'order_index':no,'variable_priority':priority,'score':score,'cubic_pair_count':pairs3,'total_parameter_terms':terms,'profiles':complexities};profiles.append(rec)
 if best is None or score<best['score']:
  quadrics=[]
  for row in G:
   dd={}
   for mon,p in zip(mons,row):
    for e,c in p.to_dict().items():dd[mon+tuple(e)]=c
   quadrics.append(str(vc.from_dict(dd)))
  best={**rec,'quadrics':quadrics,'leading_monomials':lms};print('BETTER_Q_MONOMIAL_ORDER',no,priority,'score',score,'seconds',time.monotonic()-st,flush=True)
 if time.monotonic()-st>35:break
report={'status':'EXACT_G2_ROW_REDUCED_ORDER_PROPOSALS_NOT_TRUNCATED_GB_PROOF','best':best,'profiles':profiles,'seconds':time.monotonic()-st};Path('work/6036_quadric_monomial_order_profiles.json').write_text(json.dumps(report,indent=2)+'\n');print('BEST_Q_MONOMIAL_ORDER',best['variable_priority'],'terms',best['total_parameter_terms'],'profiles',best['profiles'],'seconds',report['seconds'],flush=True)
