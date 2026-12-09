import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
x=s.symbols('xi:10');cases=[('d_000','A',{x[9]:0,x[6]:0,x[5]:0,x[2]:0,x[0]:1,x[3]:x[1]**2/4}),('d_000','B',{x[8]:0,x[6]:0,x[5]:0,x[2]:-x[7]}),('d_000','C',{x[8]:0,x[6]:0,x[2]:-2*x[7],x[0]:0})]
for name,label,sub in cases:
 r=json.loads(Path('work/327_N3_'+name+'_pf.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(r['Cr'])).subs(sub,simultaneous=True).applyfunc(s.expand);print('CASE',name,label,flush=True)
 for j in range(11):
  nz=[('abcd'[k//4]+'abcd'[k%4],str(s.factor(v)))for k,v in enumerate(F[:,j])if v!=0]
  if len(nz)<=3:print(j,nz,flush=True)

 vs=sorted(F.free_symbols,key=str);field=GaussianField(vs);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(F[:,j])if v!=0]for j in range(11)];dims,rep=hilbert(rels,field,4);print('DIMS',dims,flush=True);R=F.T.rref()[0][:6,:]
 for j in range(6):print('REL',[(str('abcd'[k//4])+str('abcd'[k%4]),str(s.factor(v)))for k,v in enumerate(R[j,:])if v!=0],flush=True)
