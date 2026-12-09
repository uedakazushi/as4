import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
script=Path('work/2107_squared_residual_chart0.sing').read_text().replace('ideal G=slimgb(I);','I=I,u^2+8*u+8;ideal G=slimgb(I);')
try:
 r=replay(script,'squared_residual_exception_QQ','scalar_quarter_Kronecker_samples_discovery','RESIDUAL_SQUARE_DISCOVERY_PASS',timeout=45,return_stdout=True);out=r.pop('stdout');r['output']=out;print('QQ_EXCEPTION_RESULT',out[-3000:],flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-500:]};print(r,flush=True)
Path('work/2114_squared_exception_QQ_CAS.json').write_text(json.dumps(r,indent=2)+'\n')
