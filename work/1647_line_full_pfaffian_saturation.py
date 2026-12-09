import sys,json,time,concurrent.futures,sympy as s
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_nonreduced_211_cas import replay
start=time.monotonic();out=Path('work/1647_line_full_pfaffian_saturation');out.mkdir(exist_ok=True)
def one(path):
 x=json.loads(path.read_text());name=path.stem;qs=[s.sympify(q,locals=dict(zip('abcd',Y)))for q in x['quadrics']];D=reconstruct(qs,False);vv=list(D['symbols']);h=s.Symbol('h');polys={}
 for ids in combinations(range(12),8):
  p=D['pfaffian_function'](ids)
  if p:p=p.monic();polys[tuple(p.terms())]=p
 expanded=[s.Poly(p.as_expr(),*vv,domain=s.QQ).clear_denoms()[1].as_expr()for p in polys.values()];P=s.Poly(h*D['SS_Pfaffian']-1,*vv,h,domain=s.QQ).clear_denoms()[1].as_expr();print(name,'ALLPFCOUNT',len(expanded),'BUILDSECONDS',time.monotonic()-start,flush=True)
 script='ring r=0,('+','.join(map(str,vv+[h]))+'),dp;\nideal I='+','.join(s.sstr(p).replace('**','^')for p in expanded+[P])+';\nideal G=slimgb(I);print("DIMENSION");dim(G);print("BASIS");G;print("LINE_FULL_PFAFFIAN_DISCOVERY_PASS");quit;\n';(out/(name+'.sing')).write_text(script)
 t=time.monotonic()
 try:
  r=replay(script,name,'scalar_quarter_c0_line_full_exploration','LINE_FULL_PFAFFIAN_DISCOVERY_PASS',75,True);(out/(name+'.json')).write_text(json.dumps(r,indent=2)+'\n');print(name,'SUCCESS',time.monotonic()-t,r['stdout'][:200],flush=True)
 except Exception as e:(out/(name+'.failure.txt')).write_text(repr(e));print(name,'UNFINISHED',time.monotonic()-t,repr(e)[:150],flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(one,Path('work/1641_line_probes').glob('*.json')))
