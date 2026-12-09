from pathlib import Path
import inspect,sys
sys.path.insert(0,'code')
import scalar_quarter_parametric_unit_kernel as mod
src=inspect.getsource(mod.reconstruct_unit_kernel).replace('def reconstruct_unit_kernel(', 'def bezout_kernel(');src=src.replace('parameters=tuple(parameters);inverted_parameters=tuple(inverted_parameters)','parameters=tuple(parameters);inverted_parameters=tuple(inverted_parameters);u,w=parameters[2],parameters[3];bezout_steps=[]')
worker=Path('work/2233_balanced_nondeg_Bezout_kernel.py').read_text();start=worker.index("replacement='''")+len("replacement='''");end=worker.index("''';assert needle",start);replacement=worker[start:end];replacement=replacement.replace("rows[ii]=combined;rows[jj]=old;changed=True;", "rows[ii]=combined;rows[jj]=old;changed=True;bezout_steps.append({'rank':rank,'column':col,'rows':[ii,jj],'determinant':'1'});");src=src.replace('        if candidate is None:break',replacement);src=src.replace("'unit_pivot_columns':pivots}","'unit_pivot_columns':pivots,'bezout_steps':bezout_steps}")
head='''"""Global polynomial cyclic bases for both complete balanced-nondegenerate Q charts."""
import json
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y,PAIRS,RIGHT,REVLEFT,LEFT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel as standard_kernel
ROOT=Path(__file__).resolve().parents[1]
'''
tail='''
a,b,c,d=Y;x,y,u,w=s.symbols('x y u w',real=True);U0=[a*b,a*d,b*d-a*a,c*d,d*d-a*c];records=[]
for name,Q,params,free,expected_det in [('v_one',x*a*a+y*a*c+u*b*b+b*c+w*c*c,(x,y,u,w),[0,2,3,4,10,11,12,13,14,16,17,31],32768),('v_zero',x*a*a+y*a*c+b*b+c*c,(x,y),[0,1,2,3,4,5,6,7,9,10,12,13],-524288)]:
 data=bezout_kernel(U0+[Q],params,())if name=='v_one'else standard_kernel(U0+[Q],params,());assert data['kernel'].cols==12
 if name=='v_one':assert len(data['bezout_steps'])==2
 K=s.QQ.frac_field(*params);M=DomainMatrix.from_Matrix(data['kernel'][free,:]).convert_to(K);det=s.factor(M.det().as_expr());assert det==expected_det;N=(data['kernel']*M.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12)
 assert all(s.fraction(co)[1].is_number for co in N)
 records.append({'chart':name,'parameters':list(map(str,params)),'uniform_kernel_dimension':12,'polynomial_kernel':[[str(co)for co in row]for row in N.tolist()],'compact_free_rows':free,'constant_compact_minor':str(det),'max_parameter_degree':max(s.Poly(co,*params).total_degree()for co in N if co),'bezout_steps':data.get('bezout_steps',[])});print('FULL_BALANCED_NONDEG_POLYNOMIAL_KERNEL_PASS',name,flush=True)
report={'status':'PASS','scope':'BothENTIRE Qcharts v1fourparams andv0normalizedtwo params. Originalleft/rightcyclicmaps verified atALLparameters. NOparameter is inverted,not even thebinarydiscriminant. Rank6/ASareseparate.',
 'charts':records,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['RemainingPfaffianconditions/ASclassificationnotproved.','Otherglobalstrataandauditsremainopen.']}
(ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').write_text(json.dumps(report,indent=2)+'\\n');print('PASS BOTH_GLOBAL_BALANCED_NONDEGENERATE_TWELVE_DIMENSIONAL_KERNELS',flush=True)
'''
Path('code/verify_scalar_quarter_two_point_balanced_nondeg_uniform_kernels.py').write_text(head+'\n'+src+'\n'+tail)
