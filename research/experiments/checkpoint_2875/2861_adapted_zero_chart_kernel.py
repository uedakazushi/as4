from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat,fmpq
from sympy.polys.modulargcd import _integer_rational_reconstruction
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();mode='adapted';xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row[:11]]for row in data['canonical_kernel']]);h=s.symbols('h0:11')
if mode=='adapted':
 p,q,z=h[8:];vv=s.Matrix([xi*(z-p)+h[0],p+2*q-2*z+h[1],p+q-z+h[2],-p-q+z+h[3],(p+h[4])/2,(xi-1)*(p+q)+z+h[5],p+q+(xi-1)*z+h[6],p+2*q+h[7],p,q,z]);T=vv.jacobian(h);assert s.factor(T.det())==s.Rational(1,2);N=N*T
nn=native_pfaffians(N,(xi,eta),(eta,));sizes=[len(p)for ix,p in nn['sources']];print('ADAPTED_N_NNZ',sum(bool(c)for c in N),'PF_TERM_TOTAL',sum(sizes),'PF_TERM_DISTRIBUTION',sorted(sizes)[::50]);Path('work/2861_adapted_zero_chart_kernel.json').write_text(json.dumps({'status':'EXACT_INVERTIBLE_COMPACT_PLANE_DEFECT_COORDINATES','canonical_kernel':[[str(c)for c in row]for row in N.tolist()],'target_variables':'v0..v7 are the eight plane defects; v8=p,v9=q,v10=z','variable_change_determinant':'1/2','native_pfaffian_term_counts':sizes,'seconds':time.monotonic()-start},indent=2)+'\n')
