import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_multivariate_hilbert import hilbert
a,b,c,d=Y;cases=[('main10',c*c+d*d+a*b,{0:4,1:1,2:1,3:s.Rational(-1,2),4:s.Rational(-1,2),5:s.Rational(-3,2),6:s.Rational(1,2),7:s.Rational(1,2),8:-2,10:s.Rational(3,4),11:1})];out=[]
for name,q,values in cases:
 data=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,q]);C=s.zeros(12)
 for co,(j,k) in zip(data['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
 K=s.QQ_I;CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6)).matmul(CSS.inv());assert CC.sub(T.matmul(CSS).matmul(T.transpose())).is_zero_matrix;R=DM.from_Matrix(data['frame']).convert_to(K).matmul(T);rows=R.to_list();relations=[[(i,j,rows[4*i+j][col]) for i,j in itertools.product(range(4),repeat=2) if rows[4*i+j][col]] for col in range(6)];H,_=hilbert(relations,K,6);print('CANDIDATE',name,'PRIMAL',H,flush=True);dual=[[(i,j,rr[4*i+j]) for i,j in itertools.product(range(4),repeat=2) if rr[4*i+j]] for rr in R.transpose().nullspace().to_list()];E,_=hilbert(dual,K,5);print('CANDIDATE',name,'DUAL',E,flush=True);out.append({'name':name,'fullrank6':True,'H':H,'E':E});Path('work/2149_double_other_main_candidates.json').write_text(json.dumps(out,indent=2)+'\n')
