import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
chi=int(sys.argv[1]);rec=json.load(open(f'work/1941_rankone_traceful_uniform_kernel_chi{chi}.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in rec['kernel']]);a,b,c,d=Y;fixed=reconstruct([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+2*d*d+chi*a*a]);rows=fixed['free_rows'];B=N[rows,:];det=s.factor(DomainMatrix.from_Matrix(B).convert_to(s.QQ.frac_field(t)).det().as_expr());print('MINOR',chi,'rows',rows,'det',det,flush=True)
inv=DomainMatrix.from_Matrix(B).convert_to(s.QQ.frac_field(t)).inv().to_Matrix();NN=(N*inv).applyfunc(s.cancel);assert NN[rows,:]==s.eye(12);assert (NN*B-N).applyfunc(s.cancel)==s.zeros(66,12);factors=set()
for co in NN:
 for fact,e in s.factor_list(s.fraction(co)[1],t)[1]:factors.add(str(fact))
print('COMPACT_DEN_FACTORS',chi,sorted(factors),'NONZEROS',sum(co!=0 for co in NN),flush=True);Path(f'work/1943_traceful_compact_chi{chi}.json').write_text(json.dumps({'chi':chi,'free_rows':rows,'minor':str(det),'denominator_factors':sorted(factors),'kernel':[[str(co) for co in row] for row in NN.tolist()]},indent=2)+'\n')
