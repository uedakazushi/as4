import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;D=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+a*c]);v=D['symbols'];out=[]
for name,sub,targets,unit in [('z_zero',{11:0},[],True),('z_one_six_points',{11:1},[v[9],v[0]+24,v[6]-9,v[10]-3,v[1]+v[3],v[3]**2-9,v[4]**2-9,3*v[8]+5*v[3]*v[4],3*v[7]+v[3]*v[4],3*v[5]+v[3]*v[4],3*v[2]-4*v[3]*v[4]],False)]:
 print('NECESSITY_START',name,flush=True)
 try:rec=necessary_chart(D,sub,targets,'main01_'+name,'scalar_quarter_Kronecker_samples_discovery','DOUBLE_MAIN01_ALL_NECESSITY_QQ_PASS',unit=unit,timeout=45);print('NECESSITY_PASS',name,flush=True)
 except Exception as error:rec={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(rec,flush=True)
 out.append(rec)
Path('work/2171_main01_full_necessity.json').write_text(json.dumps({'cases':out,'free_rows':D['free_rows']},indent=2)+'\n')
