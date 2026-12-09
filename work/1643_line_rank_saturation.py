import sys,json,time,concurrent.futures,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
folder=Path('work/1641_line_probes');out=Path('work/1643_line_rank_saturation');out.mkdir(exist_ok=True)
def one(path):
 x=json.loads(path.read_text());n=x['full_kernel_dimension'];name=path.stem;vs=['z']+['v'+str(j)for j in range(n)]
 variables=s.symbols(' '.join(vs)); pol=[s.sstr(s.Poly(s.sympify(p),*variables,domain=s.QQ).clear_denoms()[1].as_expr())for p in x['bordered_constraints']+['z*('+x['SS_Pfaffian']+')-1']]
 script='ring r=0,('+','.join(vs)+'),dp;\noption(redSB);\nideal I='+','.join(p.replace('**','^')for p in pol)+';\nideal G=std(I);\nprint("DIMENSION");dim(G);print("BASIS");G;print("LINE_RANK_DISCOVERY_PASS");quit;\n'
 (out/(name+'.sing')).write_text(script);t=time.monotonic()
 try:
  r=replay(script,name,'scalar_quarter_c0_line_exploration','LINE_RANK_DISCOVERY_PASS',90,True);(out/(name+'.json')).write_text(json.dumps(r,indent=2)+'\n'); print(name,'SUCCESS',round(time.monotonic()-t,2),r['stdout'][:180],flush=True)
 except Exception as e:(out/(name+'.failure.txt')).write_text(repr(e));print(name,'UNFINISHED',round(time.monotonic()-t,2),repr(e)[:180],flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(one,folder.glob('*.json')))
