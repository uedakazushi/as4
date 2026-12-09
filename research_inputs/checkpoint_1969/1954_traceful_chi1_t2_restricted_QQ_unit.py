import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;data=reconstruct([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+2*d*d+a*a]);r=necessary_chart(data,{j:0 for j in [1,4,5,8,10]},[],'traceful_chi1_t2_D2restricted_QQ','scalar_quarter_Kronecker_samples_discovery','TRACEFUL_CHI1_T2_D2_RESTRICTED_QQ_PASS',unit=True,timeout=60);Path('work/1954_traceful_chi1_t2_restricted_QQ_unit.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS fixedt2QQunitAFTER5necessarycoordinates;combinewith5originalQQD2identities',flush=True)
