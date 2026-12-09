import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
r=json.loads(Path('work/327_N3_cd_0_1_0_pf.json').read_text());xx=s.symbols('xi:7');Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(r['Cr'])).applyfunc(s.expand)
for name,sub in [('A',{xx[6]:0,xx[3]:0,xx[2]:-xx[4],xx[0]:0}),('B',{xx[6]:0,xx[3]:0,xx[2]:-xx[4],xx[1]:-xx[4]})]:
 FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);print(name)
 for j in range(11):
  nz=[(k,str(s.factor(v)))for k,v in enumerate(FF[:,j])if v!=0]
  if len(nz)<=3:print(j,nz)

 vs=sorted(FF.free_symbols,key=str);field=GaussianField(vs);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v!=0]for j in range(11)];dims,rep=hilbert(rels,field,5);print('DIMS',dims,flush=True);R=FF.T.rref()[0][:6,:]
 for j in range(6):print('REL',[(str('abcd'[k//4])+str('abcd'[k%4]),str(s.factor(v)))for k,v in enumerate(R[j,:])if v!=0],flush=True)
