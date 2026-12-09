import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
x,y,t=s.symbols('x y t',real=True);rec=json.load(open('work/2282_balanced_nondeg_three_parameter_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'x':x,'y':y,'t':t}).subs({x:0,y:0,t:1})for co in row]for row in rec['kernel']]);m=s.I*s.sqrt(6);z=(6-5*m)/12;v7=s.Rational(1,4)+m/24;v10=z;v6=(-2+19*m)*z/124;v8=(-38+11*m)/(96*z);v2=(-25-5*m)/(12*z);v=s.Matrix([2-10*v7,(4*v2-10*v8)/15,v2,(50*v6+10*z)/19,-s.Rational(1,4),(6*z-8*v6)/19,v6,v7,v8,0,z,1]);
C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
K=s.QQ.algebraic_field(s.I,s.sqrt(6));CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6))*CSS.inv();assert CC.sub(T*CSS*T.transpose()).is_zero_matrix;print('EXACT_ORIGINAL_RANK_SIX_CANDIDATE_PASS',flush=True)
a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+b*c]],*[s.I*co for co in WEDGES])).convert_to(K);R=frame*T;raw=R.to_list();primal=[[(i,j,raw[4*i+j][col])for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)];HP,_=hilbert(primal,K,5);print('TONE_CANDIDATE_PRIMAL_H',HP,flush=True);orth=R.transpose().nullspace().to_list();dual=[[(i,j,rr[4*i+j])for i,j in itertools.product(range(4),repeat=2)if rr[4*i+j]]for rr in orth];HD,_=hilbert(dual,K,5);print('TONE_CANDIDATE_DUAL_H',HD,flush=True);WW=frame*CC*frame.transpose();Path('work/2304_balanced_nondeg_tone_candidate.json').write_text(json.dumps({'scope':'Oneexactcandidateonly;ASrequiresKo/fullorbitsneedseparateproof','v':list(map(str,v)),'primal_H':HP,'dual_H':HD,'W':list(map(str,WW.to_Matrix()))},indent=2)+'\n')
