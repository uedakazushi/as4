"""Exact actual candidate at formII base, with independent growth and PBW search."""
import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:0,y:q,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,q,1,0,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix;a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+q*a*c]],*[s.I*q for q in WEDGES])).convert_to(K);R=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));
rows=[]
for degree in [1,3]:
 M=DM([W[row*4**(4-degree):(row+1)*4**(4-degree)]for row in range(4**degree)],(4**degree,4**(4-degree)),K)
 if degree==3:M=M.transpose()
 MM=M.to_Matrix();M0=DM.from_Matrix(MM.subs(q,0).applyfunc(s.expand)).convert_to(s.QQ_I);_,cols=M0.rref();minor=s.factor(MM[:,list(cols)].det());print('FLATTENING_UNIT_MINOR',degree,list(cols),minor,flush=True)
print('W_MAX_DEGREE',max(s.degree(K.to_sympy(co),q)for co in W if co),flush=True)
