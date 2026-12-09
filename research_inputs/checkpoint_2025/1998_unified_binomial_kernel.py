import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
chi=int(sys.argv[1]);a,b,c,d=Y;u=s.Symbol('u',real=True);Q=[a*a,b*b,a*c-a*d,a*c-b*c,(u+1)*a*c-b*d,c*d+chi*a*b]
try:
 D=reconstruct_unit_kernel(Q,(u,),(u,));print('UNIFIED_BINOMIAL_FULL_KERNEL',chi,D['kernel'].cols,'free',D['free_rows'],flush=True);native=native_pfaffians(D['kernel'],(u,),(u,));pp=native['SS'];ss=str(pp);print('SS_TERMS',len(pp.to_dict()),'den_clear',native['unit_denominator_exponents'],flush=True)
 r={'status':'FULL_KERNEL_PASS','chi':chi,'parameter':'u!=0,tau=u+1','quadrics':list(map(str,Q)),'dimension':D['kernel'].cols,'free_rows':D['free_rows'],'kernel':[[str(co) for co in row] for row in D['kernel'].tolist()],'cleared_SS_Pfaffian':ss,'unit_denominator_exponents':native['unit_denominator_exponents'],'scope':'Explicitbinomialfamilyfullkernelonly;coverageofD/JtypesandASclassificationNOTyetproved.'}
except Exception as error:r={'status':'UNRESOLVED','chi':chi,'error':type(error).__name__+':'+str(error)[-500:]};print('UNIFIED_BINOMIAL_KERNEL_UNRESOLVED',r,flush=True)
Path(f'work/1998_unified_binomial_kernel_chi{chi}.json').write_text(json.dumps(r,indent=2)+'\n')
