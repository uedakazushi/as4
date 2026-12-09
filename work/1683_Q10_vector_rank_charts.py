import sys,json,time,concurrent.futures,sympy as s
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_nonreduced_211_cas import replay
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]);v=D['symbols'];vv=D['polynomial_ring'].gens;h=s.Symbol('h');base=D['polynomial_ring'];out=Path('work/1683_Q10_vector_rank_charts');out.mkdir(exist_ok=True)
def one(name,sub,targets):
 pols={}
 def subst(p):
  for j,co in sub.items():p=p.compose(vv[j],base.from_expr(s.sympify(co)))
  return p
 for ids in combinations(range(12),8):
  p=subst(D['pfaffian_function'](ids))
  if p:p=p.monic();pols[tuple(p.terms())]=p
 pf=subst(base.from_expr(D['SS_Pfaffian'])).as_expr();variables=[x for j,x in enumerate(v)if j not in sub]+[h]
 def fmt(p):return s.sstr(s.Poly(p,*variables,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
 script='ring r=0,('+','.join(map(str,variables))+'),dp;\noption(redSB);\nideal I='+','.join(fmt(p.as_expr())for p in pols.values())+','+fmt(h*pf-1)+';\nideal G=slimgb(I);\n'
 if targets:
  script+='if(reduce(poly(1),G)!=1){ERROR("Proper chart");}ideal TARGET='+','.join(fmt(t)for t in targets)+';ideal RT=reduce(TARGET,G);for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Necessary target");}}\n'
 script+='ideal RI=reduce(I,G);for(int k=1;k<=ncols(RI);k++){if(RI[k]!=0){ERROR("Original residual");}}print("DIMENSION");dim(G);G=interred(G);print("BASIS");G;print("Q10_FRONT_CHART_PASS");quit;\n';(out/(name+'.sing')).write_text(script);print('START',name,'PFCOUNT',len(pols),flush=True);t=time.monotonic()
 try:r=replay(script,name,'scalar_quarter_c0_Q10_front_exploration','Q10_FRONT_CHART_PASS',120,True);(out/(name+'.json')).write_text(json.dumps(r,indent=2)+'\n');print('SUCCESS',name,'SEC',time.monotonic()-t,r['stdout'][:1500],flush=True)
 except Exception as e:(out/(name+'.failure.txt')).write_text(repr(e));print('UNFINISHED',name,repr(e)[:1000],flush=True)
cases={'rank2':{1:1,2:0,10:0,11:1},'rank1_Aonly':{1:1,2:0,10:0,11:0},'rank1_Bonly':{1:0,2:0,10:1,11:0},'rank1_both':{1:1,2:0,10:1,11:0},'rank0':{1:0,2:0,10:0,11:0}}
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:
 jobs=[pool.submit(one,name,{7:1,12:0,**subs},[])for name,subs in cases.items()]
 for job in jobs:job.result()
