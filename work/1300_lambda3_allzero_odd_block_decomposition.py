import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];C=D['matrix'];B=C.extract(X,Y);print('B',B.tolist(),flush=True);assert not any(q.has(v[0],v[1],v[6],v[11],v[12],v[14])for q in B);u=s.symbols('u:72');L=s.Matrix(6,6,u[:36]);R=s.Matrix(6,6,u[36:]);rows=[]
for j in(2,3,4,5,7,8,9,10,13):
 BB=B.diff(v[j]);E=L*BB-BB*R
 rows +=[[s.diff(q,z)for z in u]for q in E]
M=DM.from_Matrix(s.Matrix(rows)).convert_to(s.QQ);N=M.nullspace().to_Matrix();print('BIMODULE_ENDOMORPHISMS',N.rows,flush=True);report={'B':[[str(c)for c in row]for row in B.tolist()],'endomorphism_dimension':N.rows,'endomorphism_basis':[[str(c)for c in row]for row in N.tolist()]};Path('work/1300_lambda3_allzero_odd_block_decomposition_report.json').write_text(json.dumps(report,indent=2)+'\n')
