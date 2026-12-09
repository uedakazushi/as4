exec(open('work/explore658_generic_rowspace_search.py').read().split("print('SHAPE'")[0])
from flint import fmpq_mat
print('SHAPE',len(sparse),len(mons),flush=True);rows=[]
for pp in sparse:
 row=[0]*len(mons)
 for k,co in pp.items():row[k]=int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime
 rows.append(row)
mat=nmod_mat(rows,prime);tr,rank=mat.transpose().rref();pivotrows=[next(k for k in range(len(sparse))if tr[j,k])for j in range(rank)];del mat,tr,rows
print('SELECTED',rank,'SECONDS',time.monotonic()-tm,flush=True);QQ=fmpq_mat([[sparse[ind].get(k,0)for k in range(len(mons))]for ind in pivotrows]);print('QQ_RREF_START',flush=True);Q,rr=QQ.rref();assert rr==rank;del QQ;print('QQ_RREF_DONE','SECONDS',time.monotonic()-tm,flush=True)
B=[{k:Q[j,k]for k in range(len(mons))if Q[j,k]}for j in range(rank)];del Q;pivots=[min(row)for row in B];pivset=set(pivots);assert len(pivset)==rank and all(row[pivots[j]]==1 and all(k not in pivset or k==pivots[j]for k in row)for j,row in enumerate(B));bi={k:j for j,k in enumerate(pivots)};freeB=[{k:v for k,v in row.items()if k not in pivset}for row in B];zero=fmpq(0)
for number,ind in enumerate(pivotrows):
 original=sparse[ind];answer={}
 for col,co in original.items():
  if col in bi:
   for k,v in freeB[bi[col]].items():
    val=answer.get(k,zero)+co*v
    if val:answer[k]=val
    else:answer.pop(k,None)
 assert answer=={k:v for k,v in original.items()if k not in pivset}
 if number%300==0:print('QQ_VERIFIED_ROWS',number,'SECONDS',time.monotonic()-tm,flush=True)
for attempt in range(4):
 AA=nmod_mat([[int(sparse[ind].get(k,zero).numerator)%prime*pow(int(sparse[ind].get(k,zero).denominator),-1,prime)%prime for k in pivots]for ind in pivotrows],prime)
 if AA.det()!=0:break
 prime=int(s.prevprime(prime))
else:raise RuntimeError('No nonzero determinant certificate')
out={'proof_prime':prime,'charge':charge_id,'selected_parents':[parents[k]for k in pivotrows],'monomials':mons,'rref_rows':[[(k,str(v))for k,v in row.items()]for row in B],'pivot_columns':pivots,'history':[{'method':'direct fmpq_mat rref','seconds':time.monotonic()-tm}],'scope':'Exact QQ rowspace factorization with a nonzero modular determinant.'};Path(sys.argv[3]+'_certificate.json.gz').write_bytes(gzip.compress(json.dumps(out).encode(),compresslevel=9));print('DIRECT_QQ_ROWSPACE_PASS',rank,'SECONDS',time.monotonic()-tm,flush=True)
