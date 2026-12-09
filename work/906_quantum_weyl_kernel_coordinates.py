import sys,json
from pathlib import Path
from itertools import combinations
import sympy as s
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
lam=int(sys.argv[1]);D=import_module('903_finite_three_model').model('simple3_lambda'+str(lam));p,q=s.symbols('p q',nonzero=True)
if lam==2:q=1/p
r=-1/q;A=s.I/(p*q);B=-s.I*p*q;C=-s.I;rels=[{(1,0):1,(0,1):-p,(3,3):p-1},{(2,0):1,(0,2):-q,(3,3):(q-1)if lam==2 else 0},{(2,1):1,(1,2):-r},{(3,0):1,(0,3):-A},{(3,1):1,(1,3):-B},{(3,2):1,(2,3):-C}];R=s.zeros(16,6)
for j,rr in enumerate(rels):
 for(a,b),co in rr.items():R[4*a+b,j]=co
S=s.zeros(6)
for a,b,co in[(0,5,1),(1,4,1/q),(2,3,p*q)]:S[a,b]=co;S[b,a]=-co
Z=D['frame'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);T=(L*R).applyfunc(s.cancel);assert(Z*T-R).applyfunc(s.cancel)==s.zeros(16,6);CC=(T*S*T.T).applyfunc(s.cancel);coords=s.Matrix([CC[a,b]for a,b in D['free_pairs']]);assert(D['kernel']*coords-s.Matrix([CC[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.cancel)==s.zeros(66,1)
for j,co in enumerate(coords):
 if co!=0:print(j,s.factor(co),flush=True)
print('SS_DET',s.factor(CC[:6,:6].det()),flush=True);Path('work/906_lambda'+str(lam)+'_coordinates.json').write_text(json.dumps({str(j):str(s.factor(co))for j,co in enumerate(coords)if co!=0},indent=2)+'\n')
