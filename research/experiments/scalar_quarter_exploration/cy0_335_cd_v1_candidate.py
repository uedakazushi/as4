import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
r=json.loads(Path('work/335_N3_sf_cd_v1_pf.json').read_text());xx=s.symbols('xi:7');u=s.Symbol('u');sub=dict(zip(xx,[0,0,0,0,-1,1,0]))|{u:0};Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(r['Cr'])).subs(sub,simultaneous=True).applyfunc(s.expand)
print('H',[s.sympify(v).subs(sub,simultaneous=True)for v in r['H']]);print('RANK',F.rank());R=F.T.rref()[0][:6,:]
for j in range(6):print('REL',[(str('abcd'[k//4])+str('abcd'[k%4]),str(s.factor(v)))for k,v in enumerate(R[j,:])if v!=0],flush=True)
field=GaussianField([s.Symbol('dummy')]);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(F[:,j])if v!=0]for j in range(11)];print(hilbert(rels,field,6)[0])
