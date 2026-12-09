import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
for name,zero,repl in [('N3_c_001',[1,3,4,5,6,8,9],{}),('N3_c_011',[1,3,4,5],{}),('N3_c_011',[5],{1:'xi6/2',2:'3*xi4',3:'xi6/2'}),('N3_c_010',[4,5,6],{}),('N3_c_010',[2,3,5,6],{}),('N3_c_000',[2,4,5,8,9],{})]:
 rec=json.loads(Path('work/327_'+name+'_pf.json').read_text());vv=s.symbols('xi:'+str(len(rec['N'])));sub={vv[j]:0 for j in zero}|{vv[j]:s.sympify(v)for j,v in repl.items()};Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in rec['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(rec['Cr'])).subs(sub,simultaneous=True).applyfunc(s.expand);vs=sorted(F.free_symbols,key=str);print('MODEL',name,zero,repl,flush=True);print('H',[s.factor(s.sympify(v).subs(sub,simultaneous=True))for v in rec['H']],flush=True)
 for j in range(11):
  nz=[(k,str(s.factor(v)))for k,v in enumerate(F[:,j])if v!=0]
  if len(nz)<=2:print('SHORTCOL',j,nz,flush=True)
 field=GaussianField(vs);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(F[:,j])if v!=0]for j in range(11)];dims,report=hilbert(rels,field,5);print('DIMENSIONS',dims,flush=True)
