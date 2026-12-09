import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d+a*b]);r=necessary_chart(D,{j:0 for j in [0,4,6,9,11]},[],'restricted_seven_QQ_unit','scalar_quarter_rankone_jordan_one_excluded','JORDAN_ONE_RESTRICTED_QQ_UNIT_PASS',unit=True,timeout=60);Path('work/2019_jordan_one_restricted_unit.json').write_text(json.dumps(r,indent=2)+'\n');print('JORDAN_ONE_RESTRICTED_UNIT_CONFIRMED',flush=True)
