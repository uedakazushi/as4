from pathlib import Path
import gzip,pickle,time,json,math
from flint import fmpz_poly,fmpz
start=time.monotonic();cofs=[]
with gzip.open('work/3108_Ccurve_sparse_field_selected.binary.gz','rb')as st:
 meta=pickle.load(st)
 for i in range(meta['rank']+6):
  den,dim,width,exps,nums=pickle.load(st);assert den==1 and dim==14 and width==1;dd={}
  for j,num in enumerate(nums):
   m=exps[j*14:(j+1)*14];assert m[-1]==0;mon=tuple(m[:12]);d=dd.setdefault(mon,{});d[m[-2]]=num
  cofs.append({m:fmpz_poly([d.get(k,0)for k in range(1+max(d))])for m,d in dd.items()})
 assert pickle.load(st)['roundtrips_exact']
n=meta['rank'];fns=meta['coordinate_functionals']
A=[[sum((int(q)*cofs[j].get(tuple(m),fmpz_poly([]))for m,q in fn),fmpz_poly([]))for j in range(n)]for fn in fns]
B=[[sum((int(q)*cofs[n+j].get(tuple(m),fmpz_poly([]))for m,q in fn),fmpz_poly([]))for j in range(6)]for fn in fns];originalA=[r[:]for r in A];originalB=[r[:]for r in B]
def exact(a,b):
 q,r=divmod(a,b);assert not r;return q

def poly_gcd(ps):
 d=fmpz_poly([])
 for p in sorted((p for p in ps if p),key=lambda p:p.degree()):
  d=d.gcd(p)
  if d==1:break
 return d
colscale=[]
for j in range(n):
 h=poly_gcd([A[i][j]for i in range(n)]);assert h
 for i in range(n):A[i][j]=exact(A[i][j],h)
 colscale.append(h);print('FIELD_COLUMN_CONTENT',j,h.degree(),max((abs(int(c)).bit_length()for c in h.coeffs()),default=0),time.monotonic()-start,flush=True)
for i in range(n):
 h=poly_gcd(A[i]+B[i]);assert h
 if h!=1:A[i]=[exact(p,h)for p in A[i]];B[i]=[exact(p,h)for p in B[i]]
print('PRIMITIVE14_MATRIX_READY','degree',max(p.degree()for r in A for p in r),'bits',max(abs(int(c)).bit_length()for r in A for p in r for c in p.coeffs()),time.monotonic()-start,flush=True)
import sys,importlib
sys.path.insert(0,'work');bridge=importlib.import_module('3073_native_polynomial_matrix');print('NATIVE_MATRIX_SOLVE_START',n,time.monotonic()-start,flush=True)
Y,D=bridge.solve(A,B,method='solve',verify=False)
with gzip.open('work/3109_Ccurve_raw_projected_solution.binary.gz','wb',compresslevel=1)as rawstream:
 pickle.dump({'status':'RAW_NATIVE_SOLUTION_FULL_COEFFICIENT_CHECK_PENDING','metadata':meta,'Y':[[[int(c)for c in q.coeffs()]for q in row]for row in Y],'D':[int(c)for c in D.coeffs()],'column_scales':[[int(c)for c in q.coeffs()]for q in colscale]},rawstream,protocol=5)
print('NATIVE_SOLUTION_SAVED_FULL_CHECK_PENDING',n,D.degree(),time.monotonic()-start,flush=True)
# original source coefficient weights are Y[i,j]/(D*colscale[i]).
weights=[]
for j in range(6):
 column=[]
 for i in range(n):
  num=Y[i][j];den=D*colscale[i];gg=num.gcd(den);num=exact(num,gg);den=exact(den,gg)
  if den.leading_coefficient()<0:num=-num;den=-den
  column.append((num,den))
 weights.append(column)
 print('SOLVED_TARGET_COLUMN',j,'num_degree',max(a.degree()for a,b in column),'den_degree',max(b.degree()for a,b in column),time.monotonic()-start,flush=True)
with gzip.open('work/3109_Ccurve_fraction_free_weights.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(meta,st,protocol=5)
 for column in weights:pickle.dump([([int(c)for c in a.coeffs()],[int(c)for c in b.coeffs()])for a,b in column],st,protocol=5)
 pickle.dump({'exact_fraction_free_solve':True},st,protocol=5)
print('FRACTION_FREE_WEIGHTS_SAVED',time.monotonic()-start,flush=True)
# Verify all compact coefficients after one common denominator per target.
results=[]
for j,column in enumerate(weights):
 denominator=fmpz_poly([1])
 for a,b in column:denominator=exact(denominator,denominator.gcd(b))*b
 numerator=[a*exact(denominator,b)for a,b in column];allmons=set(cofs[n+j])
 for i in range(n):allmons.update(cofs[i])
 failures=[]
 for m in allmons:
  lhs=sum((numerator[i]*cofs[i].get(m,fmpz_poly([]))for i in range(n)),fmpz_poly([]));rhs=denominator*cofs[n+j].get(m,fmpz_poly([]))
  if lhs!=rhs:failures.append(m)
 result={'target':j,'full_compact_identity':not failures,'compact_coefficients_checked':len(allmons),'failed_coefficients':len(failures),'common_denominator_degree':denominator.degree()};results.append(result);print('FULL_TARGET_NATIVE_IDENTITY',result,time.monotonic()-start,flush=True)
 Path('work/3109_Ccurve_fraction_free_full_identities.json').write_text(json.dumps({'status':'EXACT_PROJECTED_SOLVE_WITH_FULL_POLYNOMIAL_RECHECK','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
