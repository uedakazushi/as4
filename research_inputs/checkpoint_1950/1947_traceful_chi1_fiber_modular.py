import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_schur_cas import prepare_schur,global_unit_chart
import scalar_quarter_parametric_schur_cas as CAS
from scalar_quarter_nonreduced_211_cas import replay as actual
rec=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,2) for co in row] for row in rec['kernel']]);data={'parameters':(t,),'inverted_parameters':(),'kernel':N};pre=prepare_schur(data)
def discovery(script,name,subdir,marker,timeout=60):
 old='if(reduce(poly(1),G)!=0){ERROR("Unit control");}';new='if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}';assert old in script
 script=script.replace(old,new).replace('ring r=0,','ring r=1009,');rr=actual(script,name,subdir,marker,timeout=timeout,return_stdout=True);out=rr.pop('stdout');rr['computed_unit']='IS_UNIT' in out
 if not rr['computed_unit']:rr['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 return rr
CAS.replay=discovery
try:r=global_unit_chart(pre,'traceful_chi1_t2_GF1009','scalar_quarter_Kronecker_samples_discovery','GF1009_DISCOVERY_ONLY_PASS',timeout=45);print('GF_ONLY_RESULT',r['computed_unit'],len(r.get('GB','')),flush=True)
except Exception as e:r={'unresolved':str(e)[-400:]};print('GF_ONLY_UNRESOLVED',r,flush=True)
r['scope']='ONLYGF1009fiberdiscovery.NOtcharacteristiczeroproof.';Path('work/1947_traceful_chi1_fiber_GF1009.json').write_text(json.dumps(r,indent=2)+'\n')
