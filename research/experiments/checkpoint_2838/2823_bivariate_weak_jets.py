from pathlib import Path
import json,time,itertools
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
start0=time.monotonic();src=Path('work/2814_weak_candidate_tangent.py').read_text();src=src[:src.index("out={'status'")];exec(compile(src,'<exact_original_tangent>','exec'),globals())
maximum=6;ee,ff=s.symbols('ee ff');mon=[(a,n-a)for n in range(maximum+1)for a in range(n+1)];index={m:k for k,m in enumerate(mon)};parts={}
for row,expressions in enumerate(N.tolist()):
 for j,co in enumerate(expressions):
  for m,c in s.Poly(s.expand(co.subs({x:1+ee,y:1+ff})),ee,ff,domain=s.QQ).terms():parts.setdefault(m,{})[(row,j)]=K.from_sympy(c)
unknowns=list(range(10));R=J.extract(range(15),range(10));_,rr=R.transpose().rref();rr=list(rr);assert len(rr)==10;JI=R.extract(rr,range(10)).inv();zero=K.zero;vv=[{(0,0):v}for v in vec];CC=[[{}for j in range(12)]for i in range(12)];memo={}
def cp(m):
 for row,(i,j)in enumerate(PAIRS):
  co=K.zero
  for (a,b),vals in parts.items():
   if a<=m[0]and b<=m[1]:co+=sum((c*vv[k].get((m[0]-a,m[1]-b),zero)for(r,k),c in vals.items()if r==row),zero)
  CC[i][j][m]=co;CC[j][i][m]=-co
def coeff(ix,m):
 if not ix:return K.one if m==(0,0)else zero
 key=(ix,m)
 if key in memo:return memo[key]
 ans=zero
 for j in range(1,len(ix)):
  sign=-1 if j%2==0 else 1;rem=ix[1:j]+ix[j+1:]
  for a in range(m[0]+1):
   for b in range(m[1]+1):ans+=sign*CC[ix[0]][ix[j]].get((a,b),zero)*coeff(rem,(m[0]-a,m[1]-b))
 memo[key]=ans;return ans
idx=[tuple(range(6))+pair for pair in itertools.combinations(range(6,12),2)];cp((0,0));assert all(not coeff(ix,(0,0))for ix in idx)
for m in mon[1:]:
 cp(m);res=[coeff(ix,m)for ix in idx];dv=-(JI*DM([[res[j]]for j in rr],(len(rr),1),K));delta=dv.to_list()
 for k,j in enumerate(unknowns):vv[j][m]=delta[k][0]
 cp(m);memo={key:value for key,value in memo.items()if key[1]!=m};rem=[coeff(ix,m)for ix in idx];assert not any(rem),(m,rem)
 print('EXACT_BIVARIATE_WEAK_JET_PASS',m,time.monotonic()-start0,flush=True)
out={'status':'EXACT_FINITE_BIVARIATE_JETS_ONLY','maximum_total_degree':maximum,'monomials':mon,'coordinate_series':[[list(map(str,v.get(m,zero).to_list()))for m in mon]for v in vv],'seconds':time.monotonic()-start0};Path('work/2823_bivariate_weak_jets.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
