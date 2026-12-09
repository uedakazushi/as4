exec(open('work/explore619_macaulay_degree5.py').read().split('selected=[]')[0])
from flint import fmpq
from math import isqrt,gcd
from functools import lru_cache
import gzip
prime=2147483647;targetcharge=2;tm=time.monotonic();parents=[];selected=[]
for j,pp in enumerate(inputs):
 for k,mm in enumerate([RH.one]+variables):
  qq=pp*mm;cs={charge(mon)for mon in qq};assert len(cs)==1
  if next(iter(cs))==targetcharge:selected.append(qq);parents.append((j,k))
mons=sorted({mon for pp in selected for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};rows=[]
for pp in selected:
 row=[0]*len(mons)
 for mon,co in pp.items():row[mi[mon]]=int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime
 rows.append(row)
print('SHAPE',len(rows),len(mons),'SECONDS',time.monotonic()-tm,flush=True);mat=nmod_mat(rows,prime);ech,rank=mat.rref();print('RREF',rank,'SECONDS',time.monotonic()-tm,flush=True)
tr,rr=mat.transpose().rref();assert rr==rank;pivotrows=[next(k for k in range(len(rows))if tr[j,k])for j in range(rank)];piv=[next(k for k in range(len(mons))if ech[j,k])for j in range(rank)];pivset=set(piv);print('ROW_PIVOTS','SECONDS',time.monotonic()-tm,flush=True)
@lru_cache(None)
def reconstruct(a):
 if a==0:return fmpq(0)
 r0,r1=prime,a;s0,s1=0,1;bound=isqrt(prime//2)
 while abs(r1)>bound:
  q=r0//r1;r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1
 if not s1 or abs(s1)>bound or gcd(r1,s1)!=1 or (r1-a*s1)%prime:return None
 return fmpq(r1,s1)
B=[];fail=0
for j in range(rank):
 row={}
 for k in range(len(mons)):
  value=int(ech[j,k])
  if value:
   co=reconstruct(value)
   if co is None:fail+=1;break
   row[k]=co
 if fail:break
 assert row[piv[j]]==1 and all(k not in pivset or k==piv[j]for k in row);B.append(row)
print('RECONSTRUCTION_FAILURES',fail,'CACHED',reconstruct.cache_info(),'SECONDS',time.monotonic()-tm,flush=True)
if fail:raise RuntimeError('Need more primes; no rational certificate adopted')
# Verify the exact factorization M_selected = A * B, where A is simply
# the selected input matrix restricted to the pivot columns of B.
bi={k:j for j,k in enumerate(piv)};freeB=[{k:v for k,v in row.items()if k not in pivset}for row in B];zero=fmpq(0)
for number,ind in enumerate(pivotrows):
 pp=selected[ind];original={mi[mon]:fmpq(co)for mon,co in pp.items()};answer={}
 for col,co in original.items():
  if col in bi:
   for k,v in freeB[bi[col]].items():
    val=answer.get(k,zero)+co*v
    if val:answer[k]=val
    else:answer.pop(k,None)
 expected={k:v for k,v in original.items()if k not in pivset}
 if answer!=expected:raise RuntimeError('QQ factorization failed at selected row'+str(number))
 if number%200==0:print('VERIFIED_ROWS',number,'SECONDS',time.monotonic()-tm,flush=True)
# The selected pivot block has full rank modulo prime. This proves its
# rational invertibility, and together with the exact factorization proves
# that every row of B belongs to the span of actual input rows.
AA=nmod_mat([[rows[ind][k]for k in piv]for ind in pivotrows],prime);assert AA.det()!=0
out={'prime':prime,'charge':targetcharge,'selected_parents':[parents[k]for k in pivotrows],'rref_rows':[[(mons[k],str(v))for k,v in row.items()]for row in B],'pivot_monomials':[mons[k]for k in piv],'scope':'Exact QQ rowspace factorization of actual polynomial multiples;not inferred from a finitefield solution.'};Path('work/647_rational_rowspace_certificate.json.gz').write_bytes(gzip.compress(json.dumps(out).encode(),compresslevel=9));print('QQ_ROWSPACE_CERTIFICATE_PASS','RANK',rank,'SECONDS',time.monotonic()-tm,flush=True)
