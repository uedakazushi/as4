import json,sympy as s
from pathlib import Path
from itertools import combinations,product
import sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K as wedges
rec=next(r for r in json.loads(Path('research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text())if r['name']=='curvilinear211');N=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);piv=N.T.rref()[1];N=N*N[list(piv),:].inv();aa,tt,bb,ee=s.symbols('a0 t beta eps');v=[0]*18
for j,co in {2:1,6:1,17:1,5:ee/2,4:ee,9:aa,12:-1/aa,7:aa*(-4*tt**2+2*ee+bb),15:bb,14:tt,11:-2*tt,10:-tt,8:2*tt,16:2*aa*tt}.items():v[j]=co
C=s.zeros(12)
for(a,b),co in zip(combinations(range(12),2),N*s.Matrix(v)):C[a,b]=co;C[b,a]=-co
Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in rec['quadrics']],*[s.I*w for w in wedges]);CSS=C[:6,:6];print('PFAFFIAN_SQUARED',s.factor(CSS.det()),flush=True)
for sign in (1,-1):
 CC=C.subs(ee,sign);assert (CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
 R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.cancel)
 data={'epsilon':sign,'domain':'a0*(beta+eps-4*t^2)!=0','relations':[[str(R[i,j])for i in range(16)]for j in range(6)]};Path(f'work/687_curv211_relations_eps{sign}.json').write_text(json.dumps(data,indent=2)+'\n')
 print('EPS',sign,flush=True)
 for j in range(6):print(' + '.join('('+str(R[i,j])+')'+''.join('abcd'[x]for x in divmod(i,4))for i in range(16)if R[i,j]),flush=True)
