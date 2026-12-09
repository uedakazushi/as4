import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import quotient
u,A,B,Dvar=s.symbols('u A B Dvar',real=True);tau=u+1;Delta=tau**3+tau*(A+B)-A*B;C0=A*(B+1)+B*(tau*tau+tau+1)+tau*tau;DD=-C0/Delta
rec=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in rec['kernel']]);a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);val={0:A,1:B,2:tau,5:1,6:Dvar,10:B,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
C=C.applyfunc(s.cancel);assert all(not s.fraction(co)[1].free_symbols for co in C);order=[0,1,5,2,3,4];CP=C[order,order];M=CP[:3,3:];assert CP[:3,:3]==s.zeros(3) and CP[3:,3:]==s.zeros(3)

E=[0,1,5,6,11];O=[2,3,4,7,8,9,10];assert C[E,E]==s.zeros(5) and C[O,O]==s.zeros(7);L=C[E,O]
for row in L.tolist():print([str(s.factor(co.subs(u,s.Symbol('t')-1))) for co in row],flush=True)
Path('work/2062_main_explicit_C_block.json').write_text(json.dumps([[str(co) for co in row] for row in L.tolist()],indent=2)+'\n')
