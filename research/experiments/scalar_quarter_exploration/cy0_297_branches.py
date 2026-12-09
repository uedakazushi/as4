import json,sympy as s,sys
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('work/296_conic_pf.json'))[1];C=s.Matrix(r['C']);u=s.symbols('u:14');Dinv=s.diag(*([1]*5+[s.I]*6));B=Dinv*C*Dinv;a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*a,a*b,a*c,a*d,b*c]),*K);out=[]
for name,sub,free,pi in [('axis',{u[3]:0,u[9]:1,u[12]:0,u[13]:0,u[10]:0,u[11]:0,u[6]:0},[u[j]for j in[0,1,2,4,5,7,8]],s.Matrix([[0,0,1,0],[0,0,0,1]])),('mixedA',{u[3]:0,u[9]:1,u[12]:1,u[13]:0,u[10]:0,u[6]:0,u[5]:0,u[8]:u[11],u[2]:0},[u[j]for j in[0,1,4,7,11]],s.Matrix([[0,1,-1,0],[0,0,0,1]])),('mixedB',{u[3]:0,u[9]:1,u[12]:1,u[13]:0,u[10]:0,u[6]:0,u[5]:0,u[8]:0,u[11]:0,u[7]:-2*u[4]},[u[j]for j in[0,1,2,4]],s.Matrix([[0,1,-1,0],[0,0,0,1]]))]:
 F=(Z*B.subs(sub,simultaneous=True)).applyfunc(s.expand);Q=s.kronecker_product(pi,pi)*F;print(name,'QUOTIENT',Q,flush=True)
 if name!='axis':
  T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(s.QQ_I.frac_field(*free)).rref()[1]);print(name,'A3',64-rank,flush=True)
 out.append({'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'quotient':Q.tolist()})
Path('work/297_branches.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
