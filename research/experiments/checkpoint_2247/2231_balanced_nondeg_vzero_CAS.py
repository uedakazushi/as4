import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_schur_cas import prepare_schur
from scalar_quarter_nonreduced_211_cas import replay
x,y=s.symbols('x y',real=True);rec=json.load(open('work/2229_balanced_nondeg_v_zero_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'x':x,'y':y})for co in row]for row in rec['kernel']]);pre=prepare_schur({'kernel':N,'parameters':(x,y),'inverted_parameters':()});h=s.Symbol('h');vs=list(pre['symbols'])+[x,y,h]
def fmt(pp):return s.sstr(s.Poly(pp.as_expr()if hasattr(pp,'as_expr')else pp,*vs,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
print('FULL_P_FACTOR',s.factor(pre['SS'].as_expr()),flush=True)
script='ring balancedNzero=0,('+','.join(map(str,vs))+'),dp;\nideal I='+','.join(fmt(pp)for pp in pre['borders']if pp)+','+fmt(h*pre['SS'].as_expr()-1)+';\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("BALANCED_NONDEG_VZERO_QQ_DISCOVERY_PASS");quit;\n';Path('work/2231_balanced_nondeg_vzero.sing').write_text(script)
try:
 rr=replay(script,'balanced_nondeg_vzero_global_QQ','scalar_quarter_Kronecker_samples_discovery','BALANCED_NONDEG_VZERO_QQ_DISCOVERY_PASS',timeout=50,return_stdout=True);txt=rr.pop('stdout');rr['unit']='IS_UNIT'in txt;rr['output']=txt;print(txt[-15000:],flush=True)
except Exception as er:rr={'status':'UNRESOLVED','reason':type(er).__name__+':'+str(er)[-500:]};print(rr,flush=True)
Path('work/2231_balanced_nondeg_vzero_CAS.json').write_text(json.dumps(rr,indent=2)+'\n')
