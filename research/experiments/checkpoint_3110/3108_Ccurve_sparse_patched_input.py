from pathlib import Path
p=Path('work/3104_Ccurve_dense_cover_input.py').read_text();exec(compile(p[:p.index('rows=[]')],'Ccurve_integer_residual_pool','exec'))
from flint import nmod_poly,fmpz
for i,pp in enumerate(pool):
 powers=[]
 for F in [g[-2],2*g[-2]-1,g[-2]+1,g[-2]-2]:
  k=0
  while pp:
   q,r=divmod(pp,F)
   if r:break
   pp=q;k+=1
  powers.append(k)
 assert pp and all(c.denominator==1 for c in pp.coeffs());pool[i]=pp;poolmeta[i]['removed_known_unit_powers']=powers
print('SPARSE_C_POOL_UNITS_REMOVED',len(pool),time.monotonic()-start,flush=True)
dds=[pp.to_dict()for pp in pool];maxpower=max(int(m[-2])for dd in dds for m in dd)
def pivots(E,rank):
 j=0;out=[]
 for i in range(rank):
  while not E[i,j]:j+=1
  out.append(j);j+=1
 return out

def point_rows(xx,prime):
 powers=[pow(xx,k,prime)for k in range(maxpower+1)];rows=[]
 for dd in dds:
  d={}
  for m,c in dd.items():d[m[:12]]=(d.get(m[:12],0)+int(c.numerator)*powers[int(m[-2])])%prime
  rows.append([d.get(m,0)for m in mons])
 return rows
factors=json.loads(Path('work/3107_Ccurve_denominator_factorization.json').read_text())['factors'];points=[];pointdata=[];inds=[];rank=35
for fi,rec in enumerate(factors):
 found=False
 for prime in [1000000007,32003,32009,32027,65537,1000000009,32051,65539]:
  if not fmpz(prime).is_prime():continue
  ff=nmod_poly([int(c)%prime for c in rec['coefficients']],prime)
  if ff.degree()!=rec['degree']:continue
  for q,k in ff.factor()[1]:
   if q.degree()!=1:continue
   xx=(-int(q[0])*pow(int(q[1]),-1,prime))%prime
   if not(xx and(2*xx-1)%prime and(xx+1)%prime and(xx-2)%prime):continue
   rows=point_rows(xx,prime);A=nmod_mat(rows,prime);actual=int(A.rank());print('SPARSE_C_FACTOR_POINT_RANK',fi,prime,xx,actual,time.monotonic()-start,flush=True)
   if actual!=rank:continue
   E,r2=A.transpose().rref();points.append({'factor_index':fi,'prime':prime,'xi':xx});pointdata.append(rows);inds.append(pivots(E,rank));found=True;break
  if found:break
 if not found:raise AssertionError('No full-rank modular embedding for remaining denominator factor')
assert len(points)==2
for lam in range(1,2*rank+2):
 combined=[nmod_mat([[(rows[inds[0][i]][j]+lam*rows[inds[1][i]][j])%pt['prime']for j in range(len(mons))]for i in range(rank)],pt['prime'])for rows,pt in zip(pointdata,points)]
 if all(A.rank()==rank for A in combined):break
else:raise AssertionError('No simultaneous full-row-rank pair sum')
cols=[]
for A in combined:E,r2=A.rref();cols.append(pivots(E,rank))
for mu in range(1,2*rank+2):
 square=[nmod_mat([[(int(A[i,cols[0][j]])+mu*int(A[i,cols[1][j]]))%pt['prime']for j in range(rank)]for i in range(rank)],pt['prime'])for A,pt in zip(combined,points)]
 if all(A.det()for A in square):break
else:raise AssertionError('No simultaneous full-rank coefficient-functional pair sum')
print('SPARSE_C_PATCH_SELECTED',lam,mu,points,time.monotonic()-start,flush=True)
ss=[pool[inds[0][i]]+lam*pool[inds[1][i]]for i in range(rank)];tt=[];targetden=[]
for r in rs:
 den=fmpz(1)
 for c in r.p.coeffs():den=den.lcm(c.denominator)
 tt.append(r.p*den);targetden.append(str(den))
combos=[[[inds[0][i],1],[inds[1][i],lam]]for i in range(rank)];fns=[[[[int(e)for e in mons[cols[0][j]]],1],[[int(e)for e in mons[cols[1][j]]],mu]]for j in range(rank)];meta={'scope':'Ccurve sparse patched integer-representative sums after removalONLYknown4unitfactors; all3locREAL','rank':rank,'integer_source_pool':poolmeta,'sparse_row_combinations':combos,'coordinate_functionals':fns,'target_integer_denominators':targetden,'target_records':target_records,'basis_prefix':616,'full_necessary_DAG_count':len(allbasis),'selection_points':points,'lambda':lam,'mu':mu}
with gzip.open('work/3108_Ccurve_sparse_field_selected.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(meta,st,protocol=5)
 for pp in ss+tt:pickle.dump(codec.pack_polynomial(pp),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
Path('work/3108_Ccurve_sparse_field_selected.json').write_text(json.dumps(meta,indent=2)+'\n');print('SPARSE_C_FIELD_INPUT_READY',time.monotonic()-start,flush=True)
