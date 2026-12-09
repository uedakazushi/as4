import sys,json,itertools
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pbw
r=next(r for r in json.load(open('work/268_tangent_kernels.json'))if r['case']=='rank2_scalar');B=s.Matrix(r['B']);tt=s.symbols('t:7');Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();cb=s.Matrix(list(B)).jacobian(tt);ix=cb.T.rref()[1];BI=cb[list(ix),:].inv()
A,Bb,C,D,E,F,u,v=s.symbols('A B C D E F u v');G=s.Matrix([[A,0,u,v],[0,Bb,0,0],[0,0,C,D],[0,0,E,F]])
P=s.kronecker_product(G,G)*Z;T=ZI*P[list(rows),:];assert (P-Z*T).applyfunc(s.expand)==s.zeros(16,10);BN=(T*B*T.T).applyfunc(s.expand);new=(BI*s.Matrix(list(BN))[list(ix),:]).applyfunc(s.factor);assert (BN-B.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
print('full actions',new,flush=True)
out={'full_action':list(map(str,new)),'representatives':[]}
for name,params in [('first',[1,0,0,0,0,1,0]),('last',[0,1,0,0,0,1,0])]:
 FF=Z*B.subs(dict(zip(tt,params)))*Z.T;R=s.Matrix.hstack(*FF.columnspace());R=R.T.rref()[0].T.applyfunc(s.factor);print(name,R.T,flush=True);found=[]
 for perm in itertools.permutations(range(4)):
  try:ck=pbw(R[[4*i+j for i in perm for j in perm],:]);found.append([perm,ck]);break
  except (AssertionError,s.matrices.exceptions.NonInvertibleMatrixError):pass
 print('PBW',found,flush=True);out['representatives'].append({'name':name,'parameters':params,'R':[[str(t)for t in row]for row in R.tolist()],'PBW':found})
open('work/268_scalar_actions.json','w').write(json.dumps(out,indent=2)+'\n')
