import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
R=s.Matrix([[s.sympify(c)for c in row]for row in json.loads(Path('work/1268_lambda3_special_relations.json').read_text())]);K=s.QQ_I;t=s.symbols('t:16');T=s.Matrix(4,4,t);report={}
for name,sign in [('symmetric',1),('alternating',-1)]:
 eq=[]
 for col in range(6):
  M=s.Matrix(4,4,list(R[:,col]));N=T*M-sign*M.T*T.T
  eq +=[s.expand(N[j,k])for j in range(4)for k in range(j if sign==-1 else j+1,4)]
 A=s.Matrix([[s.diff(p,q)for q in t]for p in eq]);DMK=DM.from_Matrix(A).convert_to(K);N=DMK.nullspace().to_Matrix();print('CLIFFORD_UNTWIST',name,'KERNEL',N.rows,flush=True);ans={'kernel_dimension':N.rows,'basis':[[str(c)for c in row]for row in N.tolist()]}
 if N.rows:
  TS=s.Matrix(4,4,list(N[0,:]));print('DETERMINANT',s.factor(TS.det()),flush=True);ans['first_determinant']=str(s.factor(TS.det()));ans['first_fourth_power']=[[str(s.expand(c))for c in row]for row in (TS**4).tolist()]
 report[name]=ans
Path('work/1299_lambda3_special_Clifford_twist_test_report.json').write_text(json.dumps(report,indent=2)+'\n')
