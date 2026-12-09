import sys,json
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
D=reconstruct([Y[0]*Y[1],Y[0]*Y[2],Y[0]*Y[3],Y[1]**2,Y[2]**2,Y[3]**2]);v=D['symbols'];targets=[v[j]for j in(0,1,3,4,5,6,8,10,11)];r=necessary_chart(D,{},targets,'all_rank_six','scalar_quarter_onepoint_monomial_reduction','ONEPOINT_MONOMIAL_RANK_SIX_REDUCTION_PASS',timeout=90);Path('work/1711_onepoint_monomial_rank_six_reduction_report.json').write_text(json.dumps(r,indent=2)+'\n')
