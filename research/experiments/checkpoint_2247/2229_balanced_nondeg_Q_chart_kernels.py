import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
a,b,c,d=Y;x,y,u,w=s.symbols('x y u w',real=True);U0=[a*b,a*d,b*d-a*a,c*d,d*d-a*c];records=[]
for name,Q,params in [('v_one',x*a*a+y*a*c+u*b*b+b*c+w*c*c,(x,y,u,w)),('v_zero',x*a*a+y*a*c+b*b+c*c,(x,y))]:
 print('START_CHART',name,flush=True)
 try:
  data=reconstruct_unit_kernel(U0+[Q],params,());rec={'status':'PASS','chart':name,'free_rows':data['free_rows'],'kernel':[[str(co)for co in row]for row in data['kernel'].tolist()],'parameters':list(map(str,params))};print('CHART_KERNEL',name,data['kernel'].shape,flush=True);Path('work/2229_balanced_nondeg_'+name+'_kernel.json').write_text(json.dumps(rec,indent=2)+'\n')
 except AssertionError as error:rec={'status':'UNRESOLVED','chart':name,'reason':str(error)};print(rec,flush=True)
 records.append(rec)
Path('work/2229_balanced_nondeg_Q_chart_kernels.json').write_text(json.dumps(records,indent=2)+'\n')
