import sys,json
from pathlib import Path
from itertools import permutations,combinations
import sympy as s
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
D=import_module('830_planar_model').model('planar_simple4');C=D['matrix'];Z=D['frame'];N=D['kernel'];v=D['symbols'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);la,mu=s.symbols('la mu');values={0:la,4:la,5:mu};su={vv:values.get(j,0)for j,vv in enumerate(v)}
for perm in permutations(range(3)):
 P=s.zeros(4);P[3,3]=1
 for j,k in enumerate(perm):P[k,j]=1
 QQ=s.kronecker_product(P,P);frame=L*QQ*Z;assert QQ*Z-Z*frame==s.zeros(16,12);CC=frame*C*frame.T;new=s.Matrix([s.expand(CC[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CC[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1);front=[s.expand(new[j].subs(su))for j in(0,1,2,4,5,6,11)];print(perm,front,flush=True)
