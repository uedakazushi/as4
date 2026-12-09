import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
script=Path('work/2146_double_curve_generic_field.sing').read_text().replace('genericFieldRing=(0,t)','genericFieldRing=(1009,t)').replace('DOUBLE_CURVE_GENERIC_FIELD_DISCOVERY_ONLY','DOUBLE_CURVE_GF_FUNCTION_FIELD_DISCOVERY_ONLY')
try:
 r=replay(script,'double_curve_GF1009t','scalar_quarter_Kronecker_samples_discovery','DOUBLE_CURVE_GF_FUNCTION_FIELD_DISCOVERY_ONLY',timeout=30,return_stdout=True);out=r.pop('stdout');r['unit_GF_function_field_only']='IS_UNIT' in out;r['output']=out;print('GF_FUNCTION_FIELD_RESULT',out[-3500:],flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-350:]};print(r,flush=True)
r['scope']='GF1009(t) discovery only; no characteristic-zero/all-parameter conclusion.';Path('work/2166_double_curve_GF_probe.json').write_text(json.dumps(r,indent=2)+'\n')
