import sys,json,time,sympy as s,concurrent.futures
from itertools import combinations
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_nonreduced_211_cas import replay
a,b,c,d=Y;data={'Q01':reconstruct([a*a,a*b,b*b,a*c,a*d,b*c]),'Q02':reconstruct([a*a,a*b,b*b,a*c-b*d,a*d,b*c])};out=Path('work/1694_Q01_Q02_front_probes');out.mkdir(exist_ok=True)
def one(model,name,sub):
 D=data[model];v=D['symbols'];base=D['polynomial_ring'];h=s.Symbol('h');polys={}
 def su(pp):
  for j,co in sub.items():pp=pp.compose(base.gens[j],base.from_expr(s.sympify(co)))
  return pp
 for ids in combinations(range(12),8):
  p=su(D['pfaffian_function'](ids))
  if p:p=p.monic();polys[tuple(p.terms())]=p
 pf=su(base.from_expr(D['SS_Pfaffian'])).as_expr();vs=[x for j,x in enumerate(v)if j not in sub]+[h]
 def fmt(p):return s.sstr(s.Poly(p,*vs,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
 script='ring r=0,('+','.join(map(str,vs))+'),dp;\nideal I='+','.join(fmt(p.as_expr())for p in polys.values())+','+fmt(h*pf-1)+';ideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original");}}print("DIMENSION");dim(G);G=interred(G);print("BASIS");G;print("NEXT_LINE_FRONT_DISCOVERY_PASS");quit;\n';case=model+'_'+name;(out/(case+'.sing')).write_text(script);print('START',case,'PFCOUNT',len(polys),flush=True);start=time.monotonic()
 try:
  r=replay(script,case,'scalar_quarter_c0_remaining_line_exploration','NEXT_LINE_FRONT_DISCOVERY_PASS',90,True);(out/(case+'.json')).write_text(json.dumps(r,indent=2)+'\n');print('SUCCESS',case,'SEC',time.monotonic()-start,r['stdout'][:1600],flush=True)
 except Exception as e:(out/(case+'.failure.txt')).write_text(repr(e));print('UNFINISHED',case,repr(e)[:180],flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:
 jobs=[pool.submit(one,'Q01','ab',{14:1,7:0}),pool.submit(one,'Q01','aa',{14:0,7:1}),pool.submit(one,'Q02','ab',{14:1,7:0,17:0}),pool.submit(one,'Q02','aa',{7:1,14:0,17:0})]
 for job in jobs:job.result()
