import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from itertools import product
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
t=s.Symbol('t',real=True);root=-3+2*s.sqrt(2);r=json.load(open('work/1943_traceful_compact_chi0.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,root) for co in row] for row in r['kernel']]);a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+root*d*d]],*[s.I*Q for Q in WEDGES]);v={2:-2,3:root+7,5:1,7:-(root+1),10:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([v.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
K=s.QQ.algebraic_field(s.I,s.sqrt(2));CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6)).matmul(CSS.inv());assert CC.sub(T.matmul(CSS).matmul(T.transpose())).is_zero_matrix;FF=DM.from_Matrix(frame).convert_to(K);RR=FF.matmul(T);print('EXCEPTION_FULL_RANK6_PASS',flush=True);squares=[]
for sign in [-1,1]:
 co=s.zeros(6,1);co[0]=sign*2*s.I;co[2]=-1;actual=RR.matmul(DM.from_Matrix(co).convert_to(K));vec=s.Matrix([1,sign*s.I,0,0]);expected=DM.from_Matrix(s.kronecker_product(vec,vec)).convert_to(K)
 if actual.sub(expected).is_zero_matrix:squares.append(sign)
print('EXCEPTION_ACTUAL_SQUARES',squares,flush=True);rows=RR.to_list();rels=[[(i,j,rows[4*i+j][col]) for i,j in product(range(4),repeat=2) if rows[4*i+j][col]] for col in range(6)];H,_=hilbert(rels,K,4);print('EXCEPTION_EXACT_HILBERT',H,flush=True);Path('work/2100_diagonal_exception_sample.json').write_text(json.dumps({'root':str(root),'values':{str(j):str(x) for j,x in v.items()},'full_rank6':True,'actual_squares':squares,'H':H,'scope':'OnlyexplicitEoddexceptionalcandidate,notglobalclassification'},indent=2)+'\n')
