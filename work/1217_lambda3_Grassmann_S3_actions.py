import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import permutations,combinations
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];rec=json.loads(Path('work/1214_lambda3_quadratic_syzygy_structure_report.json').read_text());B=s.Matrix([[s.sympify(co,locals={str(x):x for x in v})for co in row]for row in rec['skew_matrix']]);coords=[B[j,k]for j,k in combinations(range(5),2)]+[v[j]for j in(5,10,12,13,14)];M=s.Matrix([[s.diff(q,x)for x in v]for q in coords]);MI=M.inv();bb=s.symbols('b:10');yy=s.symbols('y:5');VV=MI*s.Matrix([*bb,*yy]);Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0);actions=[];oddbasis=[];evenbasis=[]
for perm in permutations(range(3)):
 A=s.zeros(4);A[3,3]=1
 for j,k in enumerate(perm):A[k,j]=1
 T=left*s.kronecker_product(A,A)*Z;assert Z*T==s.kronecker_product(A,A)*Z;C=T*D['matrix']*T.T;cv=s.Matrix([s.expand(C[j,k])for j,k in D['free_pairs']]);new=(M*cv).subs(dict(zip(v,VV)),simultaneous=True).applyfunc(s.expand);assert all(not(q.free_symbols&set(yy))for q in new[:10]);assert new[0]in(bb[0],-bb[0]);oddbasis.append([s.diff(new[1],bb[j])for j in range(1,7)]);evenbasis.append([s.diff(new[7],bb[j])for j in range(7,10)]);actions.append({'permutation':perm,'B_coordinates':list(map(str,new[:10]))})
print('ORBIT_B02_ODD_RANK',s.Matrix(oddbasis).rank(),'ORBIT_B23_EVEN_QUOTIENT_RANK',s.Matrix(evenbasis).rank(),flush=True);print('ODD_ORBIT',oddbasis,flush=True);Path('work/1217_lambda3_Grassmann_S3_actions_report.json').write_text(json.dumps({'actions':actions,'odd_B02_orbit_rank':s.Matrix(oddbasis).rank(),'even_B23_orbit_rank':s.Matrix(evenbasis).rank()},indent=2)+'\n')
