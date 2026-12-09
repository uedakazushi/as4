from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat,fmpq
from sympy.polys.modulargcd import _integer_rational_reconstruction
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();mode='reduced';xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2865_reduced_L7_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row[:11]]for row in data['canonical_kernel']]);h=s.symbols('h0:11')
if mode=='adapted':
 p,q,z=h[8:];vv=s.Matrix([xi*(z-p)+h[0],p+2*q-2*z+h[1],p+q-z+h[2],-p-q+z+h[3],(p+h[4])/2,(xi-1)*(p+q)+z+h[5],p+q+(xi-1)*z+h[6],p+2*q+h[7],p,q,z]);T=vv.jacobian(h);assert s.factor(T.det())==s.Rational(1,2);N=N*T
nn=native_pfaffians(N,(xi,eta),(eta,));groups={}
for ix,p in nn['sources']:
 if not p:continue
 val=int(min(m[7]for m in p.to_dict()));groups.setdefault(val,[]).append(list(ix))
print('REDUCED_PF_L7_VALUATIONS',{k:len(v)for k,v in groups.items()});Path('work/2869_L7_divisible_Pfaffians.json').write_text(json.dumps({'status':'EXACT_PF_L7_VALUATION_IN_REDUCED_COORDINATES','groups':groups},indent=2)+'\n')
