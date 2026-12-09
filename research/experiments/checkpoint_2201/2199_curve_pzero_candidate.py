import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
a,b,c,d=Y;t=s.Symbol('t',real=True);root=s.sqrt(2)/4;rec=json.load(open('work/2193_curve_global_seven_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,root)for co in row]for row in rec['kernel']]);values=[0,s.Rational(1,2),3*root/4,1,-s.Rational(3,2),7*root/4,-root/3];C=s.zeros(12)
for co,(j,k)in zip(N*s.Matrix(values),PAIRS):C[j,k]=co;C[k,j]=-co
K=s.QQ.algebraic_field(s.I,s.sqrt(2));CC=DM.from_Matrix(C).convert_to(K);SS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6)).matmul(SS.inv());assert CC.sub(T.matmul(SS).matmul(T.transpose())).is_zero_matrix
frame=s.Matrix.hstack(*[tensor_quad(Q)for Q in [b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+root*a*b+a*c]],*[s.I*Q for Q in WEDGES]);R=DM.from_Matrix(frame).convert_to(K).matmul(T);rows=R.to_list();relations=[[(i,j,rows[4*i+j][col])for i,j in itertools.product(range(4),repeat=2)if rows[4*i+j][col]]for col in range(6)];H,_=hilbert(relations,K,4);print('PZERO_EXACT_PRIMAL_H',H,flush=True);out={'scope':'Onlyexplicitp0candidateatt=sqrt2/4,notyetallp0necessity/orbitformalized','fullrank6':True,'H':H}
if H==[1,4,10,20,35]:
 dual=[[(i,j,rr[4*i+j])for i,j in itertools.product(range(4),repeat=2)if rr[4*i+j]]for rr in R.transpose().nullspace().to_list()];E,_=hilbert(dual,K,5);out['E']=E;print('PZERO_EXACT_DUAL_H',E,flush=True)
Path('work/2199_curve_pzero_candidate.json').write_text(json.dumps(out,indent=2)+'\n')
