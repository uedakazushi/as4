import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import permutations
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_full');v=D['symbols'];z=s.Symbol('z');data=json.loads(Path('work/1166_fullflag_branch1_growth_report.json').read_text());su={v[int(j)]:s.sympify(co,locals={'z':z})for j,co in data['coords'].items()};C=D['matrix'].subs(su);Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0);reports=[]
for perm in permutations(range(3)):
 A=s.zeros(4);A[3,3]=1
 for j,k in enumerate(perm):A[k,j]=1
 T=L*s.kronecker_product(A,A)*Z;CN=T*C*T.T;cv=[s.factor(CN[j,k])for j,k in D['free_pairs']];base=cv[0];off=cv[2]
 if off==0:print('OFFZERO',perm,flush=True);continue
 vals=[]
 for j in range(15):
  d=D['weights'][j][1] if 'weights'in D else (0 if j in(0,1,6)else 1 if j in(2,3,5,7,8,10)else 2 if j in(4,9,11,13)else 3)
  vals.append(s.factor(cv[j]*base**(d-1)/off**d))
 print(perm,'v7',vals[7],'v10',vals[10],'r',vals[6],'x',vals[8],'normalization_off',off,flush=True);reports.append({'permutation':perm,'off':str(off),'coordinates':list(map(str,vals))})
Path('work/1181_fullflag_S3_branch_maps_report.json').write_text(json.dumps(reports,indent=2)+'\n')
