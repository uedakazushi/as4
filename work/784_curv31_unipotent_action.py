import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear31');C=D['matrix'];Z=D['frame'];N=D['kernel'];v=D['symbols'];lam,mu,eta=s.symbols('lam mu eta');P=s.eye(4);P[1,0]=lam;P[2,0]=mu;P[2,1]=eta;Q=s.kronecker_product(P,P);rows=Z.T.rref()[1];LI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:LI[a,rows.index(b)]if b in rows else 0);P12=(L*Q*Z).applyfunc(s.expand);assert(Q*Z-Z*P12).applyfunc(s.expand)==s.zeros(16,12);CP=(P12*C*P12.T).applyfunc(s.expand);new=s.Matrix([CP[a,b]for a,b in D['free_pairs']]);from itertools import combinations
assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
print('KAB',list(C[6,:6]),flush=True);print('KAC',list(C[7,:6]),flush=True);print('KAD',list(C[8,:6]),flush=True)
for j,co in enumerate(new):print(j,s.expand(co),flush=True)
Path('work/784_curv31_unipotent_action.json').write_text(json.dumps([str(c)for c in new],indent=2)+'\n')
