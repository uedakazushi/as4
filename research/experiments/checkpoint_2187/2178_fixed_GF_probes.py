import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
out=[]
for name in ['main11','boundary11']:
 script=Path('work/2144_double_'+name+'_Schur.sing').read_text().replace('scalarQuarterRing=0,','scalarQuarterRing=1009,');print('FIXED_GF_START',name,flush=True)
 try:
  r=replay(script,'fixed_'+name+'_GF1009','scalar_quarter_Kronecker_samples_discovery','DOUBLE_FINITE_SCHUR_DISCOVERY_PASS',timeout=25,return_stdout=True);txt=r.pop('stdout');r['unit_GF_only']='IS_UNIT' in txt;r['output']=txt;print('FIXED_GF_RESULT',name,txt[-2800:],flush=True)
 except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-350:]};print(r,flush=True)
 r['name']=name;out.append(r);Path('work/2178_fixed_GF_probes.json').write_text(json.dumps(out,indent=2)+'\n')
