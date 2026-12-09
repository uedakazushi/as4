import sympy as s,json,time,resource
from pathlib import Path
from itertools import product,combinations
from functools import lru_cache
from sympy.polys.rings import ring
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();words=list(product(range(4),repeat=4));seen=set();orbits=[]
for w in words:
 if w in seen or any(w[j]==w[(j+1)%4]for j in range(4)):continue
 orb=[];v=w
 for k in range(4):orb.append(v);v=v[-1:]+v[:-1]
 seen.update(orb)
 if len(set(orb))==4:orbits.append(orb)
assert len(orbits)==18
R,*tt=ring(' '.join('t'+str(j)for j in range(18)),s.QQ_I);coef={}
for j,orb in enumerate(orbits):
 for k,w in enumerate(orb):coef[w]=(-s.QQ_I.from_sympy(s.I))**k*tt[j]
edges=[(a,b)for a,b in product(range(4),repeat=2)if a!=b];W=[[coef.get(a+b,R.zero)for b in edges]for a in edges];assert all(W[a][b]==-W[b][a]for a,b in product(range(12),repeat=2))
@lru_cache(None)
def pf(ix):
 if not ix:return R.one
 return sum(((-1)**(k+1)*W[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),R.zero)
repeated=[j for j,orb in enumerate(orbits)if len(set(orb[0]))==3];counts={};small=[]
for ix in combinations(range(12),8):
 p=pf(ix);counts[len(p)]=counts.get(len(p),0)+1
 if len(p)<=2:small.append({'indices':ix,'terms':[(mon,str(co))for mon,co in p.terms()]})
report={'orbits':[o[0]for o in orbits],'weights':[[o[0].count(j)for j in range(4)]for o in orbits],'repeated':repeated,'pfaffian_term_histogram':counts,'small':small,'seconds':time.monotonic()-start};Path('work/639_word_frame.json').write_text(json.dumps(report,indent=2)+'\n');print('TERMS',counts,'SMALL',small,'SECONDS',report['seconds'],flush=True)
