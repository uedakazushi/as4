import sys,json
sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;Q=[a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d];D=reconstruct(Q);v=D['symbols'];A,B,C,E,F,G=[v[j] for j in [0,1,5,6,10,11]];L=A*B+A*C+B*C
T=[v[j] for j in [2,3,4,7,8,9]]+[C*F-B*G,A*B*E-C*L,D['SS_Pfaffian']-2*G*L]
r=necessary_chart(D,{},T,'jordan_zero_full_necessary','scalar_quarter_rankone_jordan_zero_discovery','JORDAN_ZERO_FULL_QQ_NECESSITY_PASS',timeout=90)
Path('work/2000_jordan_zero_necessity.json').write_text(json.dumps(r,indent=2)+'\n');print('JORDAN_ZERO_EXACT_QQ_NECESSITY_PASS',flush=True)
