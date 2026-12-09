import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y,reconstruct
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
a,b,c,d=Y;x,y,u,v,w=s.symbols('x y u v w',real=True);U0=[a*b,a*d,b*d-a*a,c*d,d*d-a*c];Q=x*a*a+y*a*c+u*b*b+v*b*c+w*c*c
print('START_FULL_FIVE_PARAMETER_CONSTANT_PIVOT_KERNEL',flush=True)
try:
 data=reconstruct_unit_kernel(U0+[Q],(x,y,u,v,w),());print('FULL_FIVE_PARAMETER_KERNEL',data['kernel'].shape,flush=True);Path('work/2228_balanced_nondeg_all_Q_kernel.json').write_text(json.dumps({'kernel':[[str(co)for co in row]for row in data['kernel'].tolist()],'free_rows':data['free_rows'],'scope':'AllfiveparametersuniformkernelONLY;rank6/ASnotclaimed.'},indent=2)+'\n')
except AssertionError as error:print('FULL_CONSTANT_PIVOT_UNRESOLVED',str(error),flush=True)
records=[]
for values in [(0,0,0,1,0),(1,0,0,1,0),(0,1,0,1,0),(1,1,0,1,0),(0,0,1,0,1),(1,0,1,0,1),(1,1,1,1,1)]:
 qq=Q.subs(dict(zip((x,y,u,v,w),values)));dd=reconstruct(U0+[qq],bordered=False);print('SAMPLE_KERNEL',values,dd['kernel'].cols,flush=True);records.append({'q':list(values),'dimension':dd['kernel'].cols})
Path('work/2228_balanced_nondeg_Q_samples.json').write_text(json.dumps(records,indent=2)+'\n')
