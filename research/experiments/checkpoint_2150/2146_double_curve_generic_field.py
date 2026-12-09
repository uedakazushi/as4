import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_schur_cas import prepare_schur
from scalar_quarter_nonreduced_211_cas import replay
t=s.Symbol('t',real=True);rec=json.load(open('work/2133_unbalanced_double_main_compact.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in rec['kernel']]);pre=prepare_schur({'kernel':N,'parameters':(t,),'inverted_parameters':()});v=pre['symbols'];h=s.Symbol('h');variables=list(v)+[h]
def fmt(pp):return s.sstr(s.Poly(pp.as_expr() if hasattr(pp,'as_expr') else pp,*variables,t,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
script='ring genericFieldRing=(0,t),('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp) for pp in pre['borders'] if pp)+','+fmt(h*pre['SS'].as_expr()-1)+';\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Genericoriginalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("DOUBLE_CURVE_GENERIC_FIELD_DISCOVERY_ONLY");quit;\n'
Path('work/2146_double_curve_generic_field.sing').write_text(script);print('GENERIC_FIELD_INPUT',len(script),flush=True)
try:
 r=replay(script,'double_curve_generic_QQt','scalar_quarter_Kronecker_samples_discovery','DOUBLE_CURVE_GENERIC_FIELD_DISCOVERY_ONLY',timeout=45,return_stdout=True);out=r.pop('stdout');r['unit_generic_only']='IS_UNIT' in out;r['output']=out;print('GENERIC_ONLY_RESULT',out[-3500:],flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(r,flush=True)
r['scope']='Exploratory QQ(t) computation ONLY. NOallparameterconclusion;hiddenpolesnotyettrackedbyoriginalliftidentities.';Path('work/2146_double_curve_generic_field.json').write_text(json.dumps(r,indent=2)+'\n')
