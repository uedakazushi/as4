import sys,json
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'curv3_flag_b_eps0');Z=D['frame'];C=D['matrix'];v=D['symbols'];gamma,epsilon,A=s.symbols('gamma epsilon A');P=s.eye(4);P[2,0]=gamma;P[3,0]=A;P[2,1]=epsilon;rows=Z.T.rref()[1];T=(Z[list(rows),:].inv()*(s.kronecker_product(P,P)*Z)[list(rows),:]).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);CC=(T*C*T.T).applyfunc(s.expand);new=s.Matrix([CC[a,b]for a,b in D['free_pairs']]);assert(D['kernel']*new-s.Matrix([CC[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
for j in range(15):
 if new[j]!=v[j]:print(j,s.expand(new[j]-v[j]),flush=True)
print('ZERO0',new[0]-v[0],flush=True);Path('work/967_curv_flag_b0_action.json').write_text(json.dumps({str(j):str(new[j])for j in range(15)},indent=2)+'\n')
