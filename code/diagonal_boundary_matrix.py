"""Raw homogeneous degree-four boundary matrices, before any parameter division."""
import functools,itertools
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,nmod_mpoly_ctx,nmod_mat
PAIRS=list(itertools.combinations_with_replacement(range(8),2))
@functools.cache
def monomial_rows():
 rows=[]
 for word in itertools.combinations_with_replacement(range(8),4):
  ex=[word.count(j)for j in range(8)];rows.append(sum(e<<(4*j)for j,e in enumerate(ex)))
 return sorted(rows)
def fresh_boundary_columns(source,permutation=None):
 ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('u'+str(j)for j in range(8)));n,*u=ctx.gens();perm=list(range(8))if permutation is None else list(permutation);assert sorted(perm)==list(range(8));sub=[n]+[u[j]for j in perm]+[ctx.constant(0)];Q=[p.compose(*sub)for p in source['Q']];F=[p.compose(*sub)for p in source['Pf']];cols=[]
 for p in [q*u[i]*u[j]for q in Q for i,j in PAIRS]+F:
  groups={}
  for ex,c in p.to_dict().items():
   assert sum(ex[1:])==4;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[1:]));groups.setdefault(row,{})[int(ex[0])]=c
  cols.append({row:fmpq_poly([cs.get(e,fmpq(0))for e in range(max(cs)+1)])for row,cs in groups.items()})
 assert len(cols)==1035 and len(monomial_rows())==330;assert set().union(*(set(c)for c in cols))==set(monomial_rows());return cols

def modular_boundary_minor(source,linear,prime,at,selected_sources=None):
 assert len(linear)==8;ctx9=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in range(9)),prime);ctx8=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(8)),prime);u=list(ctx8.gens());zero=ctx8.constant(0);last=-sum((int(c)*v for c,v in zip(linear,u)),zero);sub=u+[last]
 def specialize(poly):
  dd={}
  for ex,c in poly.to_dict().items():
   den=int(c.denominator)%prime;assert den;value=int(c.numerator)*pow(den,-1,prime)%prime*pow(int(at),int(ex[0]),prime)%prime;dd[ex[1:]]=(dd.get(ex[1:],0)+value)%prime
  return ctx9.from_dict({m:c for m,c in dd.items()if c}).compose(*sub)
 keys=list(range(1035))if selected_sources is None else list(selected_sources);assert len(keys)==len(set(keys))and all(0<=k<1035 for k in keys);qcache={};fcache={};columns=[]
 for key in keys:
  if key<540:
   qi,mi=divmod(key,36)
   if qi not in qcache:qcache[qi]=specialize(source['Q'][qi])
   i,j=PAIRS[mi];p=qcache[qi]*u[i]*u[j]
  else:
   fi=key-540
   if fi not in fcache:fcache[fi]=specialize(source['Pf'][fi])
   p=fcache[fi]
  col={}
  for ex,c in p.to_dict().items():
   assert sum(ex)==4;row=sum(int(e)<<(4*j)for j,e in enumerate(ex));col[row]=int(c)%prime
  columns.append(col)
 rows=monomial_rows();M=nmod_mat([[col.get(row,0)for col in columns]for row in rows],prime)
 if selected_sources is None:
  R,rank=M.rref()
  if rank<330:return {'rank_GF':int(rank),'minor_determinant':0}
  piv=[next(j for j in range(len(keys))if R[i,j])for i in range(330)];chosen=[keys[j]for j in piv];square=nmod_mat([[M[i,j]for j in piv]for i in range(330)],prime)
 else:
  assert len(keys)==330;chosen=keys;square=M
 det=int(square.det());return {'rank_GF':330 if det else None,'selected_sources':chosen,'monomial_rows':rows,'minor_determinant':det}
