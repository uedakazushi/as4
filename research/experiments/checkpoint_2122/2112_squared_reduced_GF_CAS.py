import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
script=Path('work/2107_squared_residual_chart0.sing').read_text().replace('ring scalarQuarterRing=0,','ring scalarQuarterRing=1009,')
try:
 r=replay(script,'squared_residual_GF1009','scalar_quarter_Kronecker_samples_discovery','RESIDUAL_SQUARE_DISCOVERY_PASS',timeout=25,return_stdout=True);out=r.pop('stdout');r['unit_GF_only']='IS_UNIT' in out;r['output']=out;print('GF_RESULT',r['unit_GF_only'],out[-2500:],flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-300:]};print(r,flush=True)
Path('work/2112_squared_reduced_GF_CAS.json').write_text(json.dumps(r,indent=2)+'\n')
