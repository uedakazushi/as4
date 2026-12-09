import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_multivariate_hilbert import hilbert
a,b,c,d=Y;data=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d]);print('KEYS',list(data),flush=True);values={0:-2,4:s.I*s.sqrt(2),5:1,11:1};C=s.zeros(12)
for co,(j,k) in zip(data['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
K=s.QQ.algebraic_field(s.I,s.sqrt(2));CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6)).matmul(CSS.inv());assert CC.sub(T.matmul(CSS).matmul(T.transpose())).is_zero_matrix;frame=data['frame'];R=DM.from_Matrix(frame).convert_to(K).matmul(T);expected=s.zeros(16,1);expected[0]=1;square=R.extract(range(16),[2]).sub(DM.from_Matrix(expected).convert_to(K)).is_zero_matrix;print('ACTUAL_a2',square,flush=True);rows=R.to_list();relations=[[(i,j,rows[4*i+j][col]) for i,j in itertools.product(range(4),repeat=2) if rows[4*i+j][col]] for col in range(6)];H,_=hilbert(relations,K,4);print('HILBERT',H,flush=True);Path('work/2136_unbalanced_double_main00_candidate.json').write_text(json.dumps({'full_rank6':True,'actual_a2':square,'H':H},indent=2)+'\n')
