import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
D=reconstruct([Y[0]**2,Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2]]);v=D['symbols'];records=[]
records.append(necessary_chart(D,{14:1,7:0},[],'abfront','scalar_quarter_c0_Q01_initial_necessity','Q01_INITIAL_NECESSITY_PASS',unit=True))
records.append(necessary_chart(D,{14:0,7:1},[v[13],v[19],v[18]**2,v[17]**2+4*v[17]+2,v[10]-v[17]*v[6]],'aafront','scalar_quarter_c0_Q01_initial_necessity','Q01_INITIAL_NECESSITY_PASS',timeout=60))
Path('work/1699_Q01_initial_necessity_report.json').write_text(json.dumps(records,indent=2)+'\n')
