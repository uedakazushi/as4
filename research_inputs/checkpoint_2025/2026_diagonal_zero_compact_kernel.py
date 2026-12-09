import sys,json
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from pathlib import Path
r=json.load(open('work/1998_unified_binomial_kernel_chi0.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in r['kernel']]);free=[1,2,3,4,10,11,12,14,20,21,23,31];field=s.QQ.frac_field(u);B=DomainMatrix.from_Matrix(N[free,:]).convert_to(field);det=s.factor(B.det().as_expr());print('D0_COMPACT_BASIS_MINOR',det,flush=True);NN=(N*B.inv().to_Matrix()).applyfunc(s.cancel);assert NN[free,:]==s.eye(12);assert (NN*N[free,:]-N).applyfunc(s.cancel)==s.zeros(66,12)
report={'status':'CHANGE_OF_BASIS_PASS','free_rows':free,'minor':str(det),'denominators':sorted({str(s.factor(s.fraction(co)[1])) for co in NN}),'kernel':[[str(co) for co in row] for row in NN.tolist()],'parameter':'u=tau-1;minorunitconditionsmustbeseparatelyrecorded'};Path('work/2026_diagonal_zero_compact_kernel.json').write_text(json.dumps(report,indent=2)+'\n');print('D0_COMPACT_KERNEL_PASS',report['denominators'],flush=True)
