import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;D=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d]);v=D['symbols'];forced=[1,2,3,6,7,8,9,10];targets=[v[j] for j in forced]+[v[0]+2*v[5],v[4]**2+2*v[5]**2]
try:r=necessary_chart(D,{},targets,'main00_full_rank6_necessary','scalar_quarter_Kronecker_samples_discovery','U21_MAIN00_FULL_NECESSITY_QQ_PASS',timeout=45);print('MAIN00_FULL_NECESSITY_PASS',flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(r,flush=True)
A,B,e=s.symbols('A B e',nonzero=True);C=B*B/A;weights=[B*C,e*B*C,A*A,B*B,e*A*C,C*C,A*B,A*C,e*A*C,B*C,e*B*C,e*C*C];vw=[s.factor(weights[PAIRS[ix][0]]*weights[PAIRS[ix][1]]) for ix in D['free_rows']];print('FREE',D['free_rows'],'WEIGHTS',list(enumerate(vw)),flush=True);print('RATIO_xy',s.cancel(vw[4]/vw[5]),'RATIO_yz',s.cancel(vw[5]/vw[11]),flush=True)
x,y,z=s.symbols('x y z');values={0:-2*y,4:x,5:y,11:z};P=s.factor(D['SS_Pfaffian'].subs({v[j]:values.get(j,0) for j in range(12)},simultaneous=True));print('P_PLANE',P,flush=True)
Path('work/2140_unbalanced_double_main00_orbits.json').write_text(json.dumps({'necessary':r,'weights':list(map(str,vw)),'free_rows':D['free_rows'],'Pplane':str(P)},indent=2)+'\n')
