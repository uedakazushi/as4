import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_schur_cas import prepare_schur
from scalar_quarter_nonreduced_211_cas import replay
t=s.Symbol('t',real=True);rec=json.load(open('work/2193_curve_global_seven_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in rec['kernel']]);pre=prepare_schur({'kernel':N,'parameters':(t,),'inverted_parameters':()});R=pre['polynomial_ring'];v=R.gens;h=s.Symbol('h');records=[]
for name,sub,timeout in [('Dzero',{6:0},25),('all',{},45)]:
 def pp(pol):
  for j,value in sub.items():pol=pol.compose(v[j],R(value))
  return pol
 variables=[s.Symbol(str(v[j]))for j in range(7)if j not in sub]+[t,h]
 def fmt(pol):return s.sstr(s.Poly(pol.as_expr()if hasattr(pol,'as_expr')else pol,*variables,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
 sources=[pp(pol)for pol in pre['borders']];P=pp(pre['SS']);script='ring curveSevenRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pol)for pol in sources if pol)+','+fmt(h*t*P.as_expr()-1)+';\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("CURVE_SEVEN_GLOBAL_QQ_DISCOVERY_PASS");quit;\n'
 Path('work/2194_curve_seven_'+name+'.sing').write_text(script);print('CURVE_SEVEN_START',name,len(script),flush=True)
 try:
  out=replay(script,'curve_seven_'+name+'_global_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_SEVEN_GLOBAL_QQ_DISCOVERY_PASS',timeout=timeout,return_stdout=True);txt=out.pop('stdout');out['unit']='IS_UNIT'in txt;out['output']=txt;print('CURVE_SEVEN_RESULT',name,txt[-4500:],flush=True)
 except Exception as error:out={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-450:]};print(out,flush=True)
 out['name']=name;records.append(out);Path('work/2194_curve_seven_global_CAS.json').write_text(json.dumps(records,indent=2)+'\n')
