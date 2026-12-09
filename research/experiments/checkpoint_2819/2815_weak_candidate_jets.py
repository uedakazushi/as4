from pathlib import Path
import json,time,itertools
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
start0=time.monotonic();src=Path('work/2814_weak_candidate_tangent.py').read_text();src=src[:src.index("out={'status'")];exec(compile(src,'<exact_original_tangent>','exec'),globals())
maximum=12;xx=s.Symbol('eps');degree=max(s.degree(c,x)if c else 0 for c in N);parts=[]
for order in range(degree+1):parts.append([[K.from_sympy(c)for c in row]for row in (N.diff(x,order).subs({x:1,y:1})/s.factorial(order)).tolist()])
cases=[]
for mode,unknowns in [('zero',list(range(10))),('full',list(range(10))+[11])]:
 R=J.extract(range(15),list(range(len(unknowns))));_,rr=R.transpose().rref();rr=list(rr);assert len(rr)==len(unknowns);JI=R.extract(rr,range(len(unknowns))).inv();vv=[[K.zero]*(maximum+1)for _ in range(12)]
 for j,v in enumerate(vec):vv[j][0]=v
 CC=[[[K.zero]*(maximum+1)for j in range(12)]for i in range(12)];memo={}
 def cp(order):
  for row,(i,j)in enumerate(PAIRS):
   co=sum((parts[a][row][k]*vv[k][order-a]for a in range(min(order,degree)+1)for k in range(12)),K.zero);CC[i][j][order]=co;CC[j][i][order]=-co
 def coeff(ix,order):
  if not ix:return K.one if order==0 else K.zero
  old=memo.setdefault(ix,[])
  while len(old)<=order:
   n=len(old);ans=K.zero
   for j in range(1,len(ix)):
    sign=-1 if j%2==0 else 1;rem=ix[1:j]+ix[j+1:]
    for ell in range(n+1):ans+=sign*CC[ix[0]][ix[j]][ell]*coeff(rem,n-ell)
   old.append(ans)
  return old[order]
 idx=[tuple(range(6))+pair for pair in itertools.combinations(range(6,12),2)];cp(0);assert all(not coeff(ix,0)for ix in idx);failed=None
 for n in range(1,maximum+1):
  cp(n);res=[coeff(ix,n)for ix in idx];dv=-(JI*DM([[res[j]]for j in rr],(len(rr),1),K));delta=dv.to_list()
  for k,j in enumerate(unknowns):vv[j][n]=delta[k][0]
  cp(n)
  for ix,data in memo.items():
   if len(data)>n:data.pop()
  rem=[coeff(ix,n)for ix in idx]
  if any(rem):failed=n;print('EXACT_WEAK_JET_OBSTRUCTION',mode,n,time.monotonic()-start0,flush=True);break
  print('EXACT_WEAK_JET_PASS',mode,n,'u11_nonzero',bool(vv[11][n]),time.monotonic()-start0,flush=True)
 cases.append({'mode':mode,'verified_order':n if failed is None else n-1,'obstruction_order':failed,'u11_series':[list(map(str,c.to_list()))for c in vv[11][:n+1]],'coordinate_series':[[list(map(str,c.to_list()))for c in v[:n+1]]for v in vv]})
Path('work/2815_weak_candidate_jets.json').write_text(json.dumps({'status':'EXACT_FINITE_JETS_ONLY_NO_GLOBAL_FAMILY_CLAIM','cases':cases,'seconds':time.monotonic()-start0},separators=(',',':'))+'\n');print('WEAK_CANDIDATE_JETS_FINISHED',time.monotonic()-start0,flush=True)
