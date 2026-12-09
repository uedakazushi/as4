import json,sympy as s
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from sympy.polys.rings import ring
names=['N3_b_000','N3_b_010','N3_b_100','N3_c_000','N3_c_001','N3_c_010','N3_c_011','N3_c_100','N3_c_101','N3_cd_0_0_0','N3_cd_0_1_0','N3_d_000','N3_d_010','N3_d_110']+['N3_bc_s0_'+str(i)+str(j)for i in(0,1)for j in(0,1)]
for name in names:
 rec=json.loads(Path('work/327_'+name+'_pf.json').read_text());n=len(rec['N']);vs=s.symbols('xi:'+str(n));rr,*_=ring(vs,s.QQ);C=[[rr.from_expr(s.sympify(v)) for v in row]for row in rec['Cr']]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 P=list(set(pf(ix).primitive()[1]for ix in combinations(range(1,11),6)if pf(ix)))
 def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,mon)if e)or'1')for mon,co in v.terms())or'0'
 text='< "work/327_'+name+'_data.sing";\nideal G=std(I);ideal P='+','.join(sf(v)for v in P)+';int j,e,ct;ct=0;for(j=1;j<=size(P);j++){for(e=1;e<=4;e++){if(reduce(P[j]^e,G)==0){ct++;break;}}}print("PF6_NIL '+name+' "+string(ct)+"/"+string(size(P)));for(j=1;j<=nvars(basering);j++){for(e=1;e<=8;e++){if(reduce(var(j)^e,G)==0){print("NIL_VAR "+string(j)+" "+string(e));break;}}}for(j=1;j<=6;j++){for(e=1;e<=4;e++){if(reduce(H[j]^e,G)==0){print("NIL_H "+string(j)+" "+string(e));break;}}}quit;\n'
 Path('work/327_'+name+'_pf6.sing').write_text(text)
Path('work/327_pf6_batch.sh').write_text('\n'.join('timeout 35 /workspace/as4-tools/singular-run work/327_'+name+'_pf6.sing > work/327_'+name+'_pf6.log 2>&1'for name in names)+'\n')
