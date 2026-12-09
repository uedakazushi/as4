import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;D=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+a*b]);v=D['symbols'];out=[]
for name,sub,targets,unit in [('z_zero',{11:0},[],True),('z_one_six_points',{11:1},[v[9],v[8]+2,v[2]-1,v[6]-2*v[4]**2,v[5]+24*v[4]**4,v[0]-64*v[4]**4,v[1]+8*v[4]**3,v[7]-8*v[4]**4,v[10]-3*v[4]**2,v[3]-16*v[4]**5,64*v[4]**6-1],False)]:
 print('NECESSITY_START',name,flush=True)
 try:rec=necessary_chart(D,sub,targets,'main10_'+name,'scalar_quarter_Kronecker_samples_discovery','DOUBLE_MAIN10_ALL_NECESSITY_QQ_PASS',unit=unit,timeout=45);print('NECESSITY_PASS',name,flush=True)
 except Exception as error:rec={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(rec,flush=True)
 out.append(rec)
r=s.Symbol('r');ee=s.Symbol('e');fw=[1,ee,1,r*r,ee*r*r,r,r,r*r,ee*r*r,1,ee,ee*r];weights=[s.rem(s.expand(fw[PAIRS[ix][0]]*fw[PAIRS[ix][1]]),r**3-1,r) for ix in D['free_rows']];print('MAIN10_FREE',D['free_rows'],'CHARACTERS',weights,flush=True);ratio=s.cancel(weights[4]/weights[11]);print('ROOT_RATIO_CHARACTER',ratio,flush=True)
Path('work/2155_main10_full_necessity.json').write_text(json.dumps({'cases':out,'free_rows':D['free_rows'],'weights':list(map(str,weights)),'root_ratio':str(ratio)},indent=2)+'\n')
