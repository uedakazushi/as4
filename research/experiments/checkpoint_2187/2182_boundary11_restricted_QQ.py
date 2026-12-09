import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;D=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*d+a*b+a*c])
try:r=necessary_chart(D,{3:0},[],'boundary11_v3zero','scalar_quarter_Kronecker_samples_discovery','BOUNDARY11_RESTRICTED_QQ_UNIT_PASS',unit=True,timeout=45);print('BOUNDARY11_ENTIRE_EXCLUSION_DISCOVERY_PASS',flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(r,flush=True)
Path('work/2182_boundary11_restricted_QQ.json').write_text(json.dumps(r,indent=2)+'\n')
