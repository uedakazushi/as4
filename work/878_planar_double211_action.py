import sys,json
from pathlib import Path
from itertools import combinations
import sympy as s
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
D=import_module('830_planar_model').model('planar_double211');C=D['matrix'];Z=D['frame'];N=D['kernel'];v=D['symbols'];B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[3,0]=Dd;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
for j,co in enumerate(new):print(j,co,flush=True)
Path('work/878_planar_double211_action.json').write_text(json.dumps(list(map(str,new)),indent=2)+'\n')
