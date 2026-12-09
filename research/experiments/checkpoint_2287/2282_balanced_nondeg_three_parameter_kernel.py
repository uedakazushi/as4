import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
x,y,t=s.symbols('x y t',real=True);a,b,c,d=Y;quadrics=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+x*a*a+y*a*c+t*b*c];print('START_THREE_PARAMETER_ORIGINAL_KERNEL',flush=True)
try:
 data=reconstruct_unit_kernel(quadrics,(x,y,t),());assert data['kernel'].cols==12;free=[0,1,2,3,4,5,6,7,9,10,12,13];at0=data['kernel'].subs({x:0,y:0,t:0});M0=at0[free,:];assert M0.det();N=(data['kernel']*M0.inv()).applyfunc(s.expand);assert N.subs({x:0,y:0,t:0})[free,:]==s.eye(12);assert all(s.fraction(co)[1].is_number for co in N);report={'status':'PASS','scope':'ALLthreeparametersoriginaluniform12kernel,no parameterinverted;constantbasischangeagreeswithpreviouscompactbasisat0. Rank6/ASnotclaimedforotherparameters.','parameters':['x','y','t'],'kernel':[[str(co)for co in row]for row in N.tolist()],'original_free_rows':data['free_rows'],'at_origin_compact_rows':free,'at_origin_minor':str(M0.det()),'max_degree':max(s.Poly(co,x,y,t).total_degree()for co in N if co)};print('THREE_PARAMETER_KERNEL_PASS',N.shape,'DEGREE',report['max_degree'],flush=True);Path('work/2282_balanced_nondeg_three_parameter_kernel.json').write_text(json.dumps(report,indent=2)+'\n')
except AssertionError as er:print('UNRESOLVED_THREE_PARAMETER_KERNEL',str(er),flush=True)
