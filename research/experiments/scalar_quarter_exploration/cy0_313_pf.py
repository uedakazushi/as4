import json,sympy as s
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from sympy.polys.rings import ring
for name,par in [('delta_nonzero','t w x'),('delta0_k1','t w'),('delta0_k0','w'),('wy0_t0','x'),('wy0_t1','x')]:
 rec=json.load(open('work/313_'+name+'.json'));C=s.Matrix(rec['C']);n=len(rec['N']);z=s.symbols('z:'+str(n));u=s.symbols('u:'+str(n));C=C.subs(dict(zip(z,u)),simultaneous=True);pars=list(s.symbols(par,seq=True));vs=pars+list(u);rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];print(name,'PF',len(P),'TOTAL_TERMS',sum(len(v)for v in P),flush=True)
 def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,mon)if e)or'1')for mon,co in v.terms())or'0'
 Path('work/313_'+name+'_data.sing').write_text('LIB "elim.lib";ring r0=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal H='+','.join(sf(h)for h in H)+';print("DATA_READY");\n')
 rec.update(Cr=[[str(v)for v in row]for row in C.tolist()],pf_indices=indices,pfaffians=[str(v.as_expr())for v in P],H=[str(v.as_expr())for v in H]);Path('work/313_'+name+'_pf.json').write_text(json.dumps(rec,indent=2)+'\n')
