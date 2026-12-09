import json,sympy as s
from pathlib import Path
from itertools import product
D=json.loads(Path('work/573_nc_normal_quartic.json').read_text());R=s.zeros(8,2)
for j,k in enumerate([6,7]):
 for w,c in D['basis'][k]['polynomial']:R[4*w[0]+2*w[1]+w[2],j]=s.expand(s.sympify(c).subs('u',1))
L=s.zeros(16,4);H=s.zeros(16,4)
for a,j in product(range(2),repeat=2):
 for w in range(8):L[8*a+w,2*a+j]=R[w,j];H[2*w+a,2*j+a]=R[w,j]
ker=L.row_join(-H).nullspace();print('INTERSECTION',len(ker),flush=True)
for vv in ker:
 W=L*vv[:4,:];F=s.Matrix(2,8,list(W));T=s.Matrix(2,8,[W[8*b+4*c+2*d+a]for a,b,c,d in product(range(2),repeat=4)]);print('RANKS',F.rank(),T.rank(),flush=True);cols=T.rref()[1];nu=F[:,list(cols)]*T[:,list(cols)].inv();nu=nu.applyfunc(s.simplify);print('NU',nu,'CHECK',s.simplify(nu*T-F)==s.zeros(2,8),flush=True)
x,y=s.symbols('x y');print('COMMUTATIVE',[s.factor(sum(R[w,j]*x**(3-bin(w).count('1'))*y**bin(w).count('1')for w in range(8)))for j in range(2)],flush=True)
print('RELATIONS',R,flush=True)
