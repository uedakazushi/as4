import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
z=s.symbols('xi:7');x=s.Symbol('x');cases=[
('u1_01','A',{z[6]:0,z[1]:-z[3],z[2]:0,z[0]:1,z[5]:-z[3]**2}),
('zero_011','A',{z[6]:0,z[4]:0,z[2]:0,z[1]:1,z[5]:-z[3]**2}),
('zero_101','A',{z[6]:0,z[2]:0,z[4]:1,z[5]:z[1]**2+z[3]**2}),
('zero_101','B',{z[4]:0,z[2]:0,z[0]:1,z[6]:-(z[1]**2+z[3]**2)/2}),
('w1_00','A',{z[6]:0,z[3]:0,z[2]:0,z[0]:1,z[5]:-(x-1)*z[1]*z[4]}),
('w1_00','B',{x:-1,z[4]:0,z[3]:0,z[2]:-1,z[0]:0,z[6]:1}),
('w1_10','A',{x:-1,z[5]:0,z[4]:0,z[3]:0,z[2]:0,z[1]:0,z[0]:-1,z[6]:1})]
for tail,label,sub in cases:
 r=json.loads(Path('work/336_N3_sf_bd_'+tail+'_pf.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(r['Cr'])).subs(sub,simultaneous=True).applyfunc(s.expand);print('CASE',tail,label,flush=True);vs=sorted(F.free_symbols,key=str)or[s.Symbol('dummy')];field=GaussianField(vs);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(F[:,j])if v!=0]for j in range(11)];dims,rep=hilbert(rels,field,5);print('DIMS',dims,flush=True)
