"""Exact probes of c0 projections beyond the completed length-three stratum."""
import sys,json,time,random,sympy as s
from pathlib import Path
from itertools import combinations,product
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K as wedges
from scalar_quarter_nonreduced_211_cas import replay
start=time.monotonic();a,b,c,d=Y;mons=[a*a,a*b,a*c,a*d,b*b,b*c,b*d,c*c,c*d,d*d];rng=random.Random(1639)
def random_space(basis):
 while True:
  m=s.Matrix([[rng.randrange(-2,3)for _ in basis]for _ in range(6)])
  if m.rank()==6:return[list(s.expand(sum(co*q for co,q in zip(row,basis)))for row in m.tolist())][0]
models={'empty_monomial':[a*a,b*b,c*c,d*d,a*b,c*d], 'empty_random':random_space(mons), 'two_reduced_sparse':[a*b+c*c,a*c,a*d,b*c,b*d,d*d], 'two_reduced_random':random_space([a*b,a*c,a*d,b*c,b*d,c*c,c*d,d*d]), 'two_fat_sparse':[b*b+c*c,a*c,a*d,b*c,b*d,d*d], 'two_fat_random':random_space([b*b,a*c,a*d,b*c,b*d,c*c,c*d,d*d]), 'one_reduced_random':random_space(mons[1:]),'line_sparse':[a*a,a*c,a*d,b*b,b*c,b*d]}
words=list(product(range(4),repeat=4));lookup={w:j for j,w in enumerate(words)};left=[lookup[w[1:]+w[:1]]for w in words];right=[lookup[w[-1:]+w[:-1]]for w in words];perm=[lookup[(w[::-1])[1:]+(w[::-1])[:1]]for w in words];pairs=list(combinations(range(12),2));reports=[]
def local_lengths(qs):
 rows=[]
 for index,x in enumerate(Y):
  vs=[y for j,y in enumerate(Y)if j!=index];G=s.groebner([s.expand(q.subs(x,1))for q in qs],*vs,order='grevlex',domain=s.QQ)
  if len(G.polys)==1 and G.polys[0].as_expr()==1:rows.append(0);continue
  if not G.is_zero_dimensional:rows.append('positive-dimensional');continue
  leads=[tuple(p.LM(order=G.order).exponents)for p in G.polys];bounds=[]
  for j in range(3):bounds.append(min(mon[j]for mon in leads if mon[j]and all(mon[k]==0 for k in range(3)if k!=j)))
  rows.append(sum(not any(all(x>=y for x,y in zip(mon,lm))for lm in leads)for mon in product(*(range(bound)for bound in bounds))))
 return rows
for name,qs in models.items():
 geometry=local_lengths(qs);frame=s.Matrix.hstack(*[tensor_quad(q)for q in qs],*[s.I*q for q in wedges]);assert frame.rank()==12
 W=s.Matrix.hstack(*[s.kronecker_product(frame[:,i],frame[:,j])-s.kronecker_product(frame[:,j],frame[:,i])for i,j in pairs]);M=W[right,:]+s.I*W;RM=M.applyfunc(s.re);assert(M-RM+s.I*RM[perm,:]).applyfunc(s.expand)==s.zeros(256,66)
 RR=DM.from_Matrix(RM).convert_to(s.QQ);rank=len(RR.rref()[1]);N=RR.nullspace().transpose().to_Matrix();dim=N.cols;assert dim==66-rank and RM*N==s.zeros(256,dim)and(W+s.I*W[left,:])*N==s.zeros(256,dim);free=N.T.rref()[1];N=N*N[list(free),:].inv();assert N[list(free),:]==s.eye(dim)
 symbols=s.symbols('v:'+str(dim));R,*vv=ring(symbols,s.QQ);C=[[R.zero for _ in range(12)]for _ in range(12)]
 for j,(x,y)in enumerate(pairs):
  co=sum((R.domain.from_sympy(N[j,k])*vv[k]for k in range(dim)),R.zero);C[x][y]=co;C[y][x]=-co
 @lru_cache(None)
 def pf(indices):
  if not indices:return R.one
  return sum(((-1 if j%2==0 else 1)*C[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),R.zero)
 P=pf(tuple(range(6)));report={'model':name,'quadrics':list(map(str,qs)),'affine_chart_lengths':geometry,'full_cyclic_constraint_rank':rank,'full_kernel_dimension':dim,'SS_Pfaffian':s.sstr(s.factor(P.as_expr())),'kernel':N.tolist()};print('LOWLENGTH_EXACT_KERNEL',name,geometry,'DIM',dim,'PSSZERO',not bool(P),'SECONDS',time.monotonic()-start,flush=True)
 folder=Path('work/1639_lowlength_probes');folder.mkdir(exist_ok=True);data=folder/(name+'.json');data.write_text(json.dumps(report,indent=2,default=str)+'\n')
 if P:
  bordered=[pf(tuple(range(6))+(x,y))for x,y in combinations(range(6,12),2)];report['bordered_Pfaffian_count']=sum(bool(q)for q in bordered);report['bordered_constraints']=[s.sstr(q.as_expr())for q in bordered]
  data.write_text(json.dumps(report,indent=2,default=str)+'\n')
 reports.append({k:v for k,v in report.items()if k not in('kernel','bordered_constraints')})
Path('work/1639_scalar_quarter_lowlength_kernel_probes_report.json').write_text(json.dumps({'scope':'Eightfixedprojectionprobesonly;noexhaustivenessorregularityclaim.','models':reports},indent=2)+'\n')
