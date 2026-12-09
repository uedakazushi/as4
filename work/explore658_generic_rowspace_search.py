import sys,json,time,gzip,resource
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from flint import nmod_mat
sys.path.insert(0,str(Path.cwd()/'code'))
from scalar_quarter_twelve_pfaffian_model import build_model
resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
RH,variables,original_inputs,units,grades=build_model()
charge=lambda mon:sum(a*b for a,b in zip(mon,grades))%4

from flint import fmpq
from math import isqrt,gcd
from functools import lru_cache
import gzip
import sys
charge_id=int(sys.argv[1]);raw=json.loads(gzip.decompress(Path(sys.argv[2]).read_bytes()));inputs=[RH.from_dict({tuple(mon):RH.domain.from_sympy(s.Rational(co))for mon,co in poly})for poly in raw];tm=time.monotonic();selected=[];parents=[]
for j,pp in enumerate(inputs):
 for k,mm in enumerate([RH.one]+variables+([variables[a]*variables[b]for a,b in __import__('itertools').combinations_with_replacement(range(15),2)]if max(map(sum,pp))<=3 else [])):
  qq=pp*mm;cs={charge(mon)for mon in qq};assert len(cs)==1
  if next(iter(cs))==charge_id:selected.append(qq);parents.append((j,k))
mons=sorted({mon for pp in selected for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};sparse=[{mi[mon]:fmpq(co)for mon,co in pp.items()}for pp in selected];modulus=1;prime=2147483647;CRT=None;expectedrank=None;history=[]
print('SHAPE',len(sparse),len(mons),flush=True)
for step in range(int(sys.argv[4])if len(sys.argv)>4 else 24):
 rows=[]
 for pp in sparse:
  row=[0]*len(mons)
  for k,co in pp.items():row[k]=int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime
  rows.append(row)
 mat=nmod_mat(rows,prime);ech,rank=mat.rref();piv=[next(k for k in range(len(mons))if ech[j,k])for j in range(rank)]
 if expectedrank is None:
  expectedrank=rank;pivots=piv;tr,rr=mat.transpose().rref();assert rr==rank;pivotrows=[next(k for k in range(len(rows))if tr[j,k])for j in range(rank)];AA=nmod_mat([[rows[ind][k]for k in piv]for ind in pivotrows],prime);assert AA.det()!=0;proofprime=prime;del AA,tr
 elif rank!=expectedrank or piv!=pivots:
  print('UNLUCKY',prime,'RANK',rank,flush=True);prime=int(s.prevprime(prime));continue
 print('MODULAR_RREF',step,prime,rank,'SECONDS',round(time.monotonic()-tm,3),flush=True)
 if CRT is None:CRT=[{k:int(ech[j,k])for k in range(len(mons))if ech[j,k]}for j in range(rank)]
 else:
  inverse=pow(modulus%prime,-1,prime)
  for j in range(rank):
   row=CRT[j]
   for k in range(len(mons)):
    b=int(ech[j,k]);a=row.get(k,0)
    if a or b:row[k]=a+modulus*(((b-a)%prime)*inverse%prime)
 modulus*=prime;del mat,ech,rows
 @lru_cache(None)
 def reconstruct(a):
  if a==0:return fmpq(0)
  r0,r1=modulus,a;s0,s1=0,1;bound=isqrt(modulus//2)
  while r1>bound:
   q=r0//r1;r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1
  if not s1 or abs(s1)>bound or gcd(r1,s1)!=1 or gcd(s1,modulus)!=1 or (r1-a*s1)%modulus:return None
  return fmpq(r1,s1)
 B=[];failed=False
 for row in CRT:
  qq={}
  for k,a in row.items():
   co=reconstruct(a)
   if co is None:failed=True;break
   if co:qq[k]=co
  if failed:break
  B.append(qq)
 rec={'step':step,'prime':prime,'modulus_bits':modulus.bit_length(),'reconstructed_rows':len(B),'reconstruction_failed':failed,'seconds':round(time.monotonic()-tm,3)};history.append(rec);Path(sys.argv[3]+'_history.json').write_text(json.dumps(history,indent=2)+'\n');print('RECONSTRUCTION',rec,flush=True)
 if not failed:
  pivset=set(pivots);bi={k:j for j,k in enumerate(pivots)};assert all(row[pivots[j]]==1 and all(k not in pivset or k==pivots[j]for k in row)for j,row in enumerate(B));freeB=[{k:v for k,v in row.items()if k not in pivset}for row in B];zero=fmpq(0);valid=True
  for number,ind in enumerate(pivotrows):
   original=sparse[ind];answer={}
   for col,co in original.items():
    if col in bi:
     for k,v in freeB[bi[col]].items():
      val=answer.get(k,zero)+co*v
      if val:answer[k]=val
      else:answer.pop(k,None)
   if answer!={k:v for k,v in original.items()if k not in pivset}:valid=False;print('QQ_FACTOR_FAIL',number,flush=True);break
   if number%300==0:print('QQ_VERIFIED_ROWS',number,'SECONDS',round(time.monotonic()-tm,3),flush=True)
  if valid:
   out={'proof_prime':proofprime,'charge':charge_id,'selected_parents':[parents[k]for k in pivotrows],'monomials':mons,'rref_rows':[[(k,str(v))for k,v in row.items()]for row in B],'pivot_columns':pivots,'history':history,'scope':'Every B row is an exact QQ linear combination of actual input multiples: M_selected=A*B and A invertible modulo proof_prime.'};Path(sys.argv[3]+'_certificate.json.gz').write_bytes(gzip.compress(json.dumps(out).encode(),compresslevel=9));print('QQ_ROWSPACE_CERTIFICATE_PASS','RANK',rank,'SECONDS',time.monotonic()-tm,flush=True);break
 prime=int(s.prevprime(prime))
else:print('NO_CERTIFICATE_WITHIN_PRIME_CAP',flush=True)
