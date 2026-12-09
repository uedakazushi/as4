import sys,json,time;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_full');v=D['symbols'];C=D['matrix'];X=[0,1,2,6,7,9];Y=[3,4,8,10,11];Z=[5];A=C.extract(X,X);K=s.QQ.frac_field(v[0],v[1],v[6]);AI=DomainMatrix.from_Matrix(A).convert_to(K).inv().to_Matrix();assert(A*AI-s.eye(6)).applyfunc(s.cancel)==s.zeros(6);mid=[v[j]for j in(4,9,11,13)];high=[v[12],v[14]];CY=C.extract(Y,Y);target=C.extract(Y,X)*AI*C.extract(X,Y);pairs=[(j,k)for j in range(5)for k in range(j+1,5)];linear=s.Matrix([[s.diff(CY[j,k],q)for q in mid]for j,k in pairs]);rr=linear.T.rref()[1];assert len(rr)==4;rhs=s.Matrix([target[j,k]for j,k in pairs]);solmid=(linear[list(rr),:].inv()*rhs[list(rr),:]).applyfunc(s.factor);su=dict(zip(mid,solmid));eqmid=[s.factor(CY[j,k].subs(su)-target[j,k])for j,k in pairs];print('MIDDLE_SOLUTIONS',dict(zip(map(str,mid),map(str,solmid))),flush=True);print('MIDDLE_CONSTRAINTS',list(map(str,eqmid)),flush=True)
CZ=C.extract(Y,Z);ctarget=(C.extract(Y,X)*AI*C.extract(X,Z)).subs(su).applyfunc(s.cancel);lin=s.Matrix([[s.diff(CZ[j],q)for q in high]for j in range(5)]);rr=lin.T.rref()[1];assert len(rr)==2;solhigh=(lin[list(rr),:].inv()*ctarget[list(rr),:]).applyfunc(s.factor);su.update(zip(high,solhigh));eqhigh=[s.factor(CZ[j].subs(su)-ctarget[j])for j in range(5)];print('HIGH_SOLUTIONS',dict(zip(map(str,high),map(str,solhigh))),flush=True);print('HIGH_CONSTRAINTS',list(map(str,eqhigh)),flush=True)
polys=[]
for q in eqmid+eqhigh:
 q=s.factor(q.subs({v[0]:1,v[2]:1}));num,den=s.cancel(q).as_numer_denom()
 if num!=0:polys.append(s.factor(num))
pf=s.factor(D['pfaffian'].as_expr().subs(su).subs({v[0]:1,v[2]:1}));print('NORMALIZED_CONSTRAINTS',list(map(str,polys)),flush=True);print('SS_PFAFFIAN',pf,flush=True)
Path('work/1152_simple_full_filtered_Schur_elimination_report.json').write_text(json.dumps({'invertible_low_block_domain':'v0*v1*v6!=0','middle_solutions':{str(q):str(co)for q,co in zip(mid,solmid)},'high_solutions':{str(q):str(co)for q,co in zip(high,solhigh)},'normalized_constraints':list(map(str,polys)),'SS_Pfaffian':str(pf),'normalizations':{'v0':1,'v2':1},'note':'Exact Schur identities;covering low-zero andv2-zero cases is separate.'},indent=2)+'\n');print('FILTERED_SCHUR_DERIVATION_PASS',flush=True)
