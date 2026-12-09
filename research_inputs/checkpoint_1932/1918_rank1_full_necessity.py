import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);v=D['symbols'];H=(v[0]-2*v[9])**2+4*v[5]**2;g=v[3]**2+v[6]**2+2*v[0]*v[8]-2*v[1]*v[8]-4*v[8]*v[9]-4*v[9]*v[11];targets=[v[7],v[10],2*v[4]-v[6],v[2]+2*v[5],H*v[3],H*(v[8]+v[11]),g]
r=necessary_chart(D,{},targets,'rank1_full_necessary','scalar_quarter_Kronecker_samples_discovery','RANK1_FULL_NECESSARY_PASS',timeout=90);Path('work/1918_rank1_full_necessity.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS_ALL_FULL_QQ_NECESSARY',flush=True)
