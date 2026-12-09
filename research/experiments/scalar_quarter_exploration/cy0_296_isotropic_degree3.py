import json,sympy as s,sys,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('work/296_conic_pf.json'))[0];C=s.Matrix(r['C']);u=s.symbols('u:14');Dinv=s.diag(*([1]*5+[s.I]*6));B=Dinv*C*Dinv;a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*a,a*b,a*c,a*d,b*c-d*d]),*K)
out=[]
for name,sub,free in [('isotropic_A',{u[3]:0,u[9]:1,u[12]:0,u[13]:0,u[10]:0,u[11]:0,u[6]:0,u[4]:0,u[1]:0},[u[j]for j in[0,2,5,7,8]]),('isotropic_B',{u[3]:0,u[9]:1,u[12]:0,u[13]:0,u[10]:0,u[11]:0,u[6]:0,u[7]:-2*u[4],u[1]:2*u[4]**2,u[5]:-u[8]/2},[u[j]for j in[0,2,4,8]])]:
 BB=B.subs(sub,simultaneous=True);F=(Z*BB).applyfunc(s.expand);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));field=s.QQ_I.frac_field(*free);rank=len(DomainMatrix.from_Matrix(T).convert_to(field).rref()[1]);print(name,'A3',64-rank,'rank',rank,flush=True);out.append({'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'free_variables':list(map(str,free)),'degree3_rank':rank})
Path('work/296_isotropic_degree3.json').write_text(json.dumps(out,indent=2)+'\n')
