import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');R=D['ring'];C=[[R.from_expr(D['matrix'][j,k])for k in range(12)]for j in range(12)]
@lru_cache(None)
def pf(ids):
 if not ids:return R.one
 return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),R.zero)
polys=[]
for ids in combinations(range(12),6):
 p=pf(ids)
 if p:polys.append((len(p),ids,p))
polys.sort(key=lambda row:(row[0],row[1]));print('NONZERO_6PFAFFIANS',len(polys),'SMALLEST',[a for a,b,p in polys[:20]],flush=True)
for size,ids,p in polys[:15]:print('BLOCK',ids,'TERMS',size,'FACTOR',s.factor(p.as_expr()),flush=True)
Path('work/1222_lambda3_six_Pfaffian_scan_report.json').write_text(json.dumps({'polynomials':[{'indices':ids,'terms':n,'polynomial':str(p)}for n,ids,p in polys],'status':'ExactQQpolynomials;noatlascoverageprovedyet'},indent=2)+'\n')
