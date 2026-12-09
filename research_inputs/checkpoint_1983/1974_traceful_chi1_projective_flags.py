import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_schur_cas import prepare_schur,global_unit_chart
import scalar_quarter_parametric_schur_cas as CAS
from scalar_quarter_nonreduced_211_cas import replay as actual
idx=int(sys.argv[1]);rec=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in rec['kernel']]);pre=prepare_schur({'parameters':(t,),'inverted_parameters':(t,),'kernel':N});pre['SS']*=pre['polynomial_ring'].from_expr(t+1)
flags=[{5:0,8:0,1:0,4:0,10:0},{5:0,8:0,1:1},{5:0,8:0,1:0,4:1},{5:0,8:0,1:0,4:0,10:1}]
def discovery(script,name,subdir,marker,timeout=60):
 old='if(reduce(poly(1),G)!=0){ERROR("Unit control");}';new='if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}';assert old in script
 rr=actual(script.replace(old,new),name,subdir,marker,timeout=timeout,return_stdout=True);out=rr.pop('stdout');rr['computed_unit']='IS_UNIT' in out
 if not rr['computed_unit']:rr['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 return rr
CAS.replay=discovery
try:r=global_unit_chart(pre,f'traceful_chi1_projective_flag{idx}','scalar_quarter_Kronecker_samples_discovery','TRACEFUL_CHI1_PROJECTIVE_FLAG_DISCOVERY_PASS',coordinate_substitutions=flags[idx],timeout=90);print('FLAG_RESULT',idx,r['computed_unit'],len(r.get('GB','')),flush=True)
except Exception as e:r={'unresolved':type(e).__name__+':'+str(e)[-500:]};print('FLAG_UNRESOLVED',idx,r,flush=True)
r.update({'flag':idx,'substitutions':flags[idx],'parameter_units':'t*(t+1)','scope':'QQdiscoveryperprojectiveflag;completecurveexclusionONLYifALL4flagsareprovedunit.'});Path(f'work/1974_traceful_chi1_flag{idx}.json').write_text(json.dumps(r,indent=2)+'\n')
