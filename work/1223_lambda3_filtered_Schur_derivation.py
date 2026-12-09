import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];C=D['matrix'];X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];A=C.extract(X,X);AI=DM.from_Matrix(A).convert_to(s.QQ.frac_field(v[0],v[1],v[6])).inv().to_Matrix();assert s.factor(A.det())==v[0]**2*v[1]**2*v[6]**2/4;CY=C.extract(Y,Y);target=C.extract(Y,X)*AI*C.extract(X,Y);high=[v[11],v[12],v[14]];pairs=[(j,k)for j in range(6)for k in range(j+1,6)];lin=s.Matrix([[s.diff(CY[j,k],q)for q in high]for j,k in pairs]);rr=lin.T.rref()[1];assert len(rr)==3;const=CY.subs(dict.fromkeys(high,0));rhs=s.Matrix([target[j,k]-const[j,k]for j,k in pairs]);sol=(lin[list(rr),:].inv()*rhs[list(rr),:]).applyfunc(s.cancel);su=dict(zip(high,sol));polys=[]
for j,k in pairs:
 pp=s.cancel(CY[j,k].subs(su)-target[j,k]);num,den=pp.as_numer_denom()
 if num!=0:polys.append(s.factor(num))
P=s.factor(D['pfaffian'].as_expr().subs(su));report={'domain':'v0*v1*v6!=0','X':X,'Y':Y,'high_solutions':{str(q):str(p)for q,p in su.items()},'constraints':list(map(str,polys)),'SS_Pfaffian':str(P),'linear_rank':3,'status':'ExactQQSchuridentities;lowproductzeroboundariesnotcovered'};Path('work/1223_lambda3_filtered_Schur_derivation_report.json').write_text(json.dumps(report,indent=2)+'\n');print('LAMBDA3_FILTERED_SCHUR',len(polys),'CONSTRAINTS',list(map(str,polys)),'PF',P,flush=True)
