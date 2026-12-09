import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
h,k,z=s.symbols('h k z')
for name in ['x1_two','x0_zero_two']:
 rec=json.load(open('work/312_'+name+'_pf.json'));u=s.symbols('u:'+str(len(rec['N'])));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F0=(Z*D*s.Matrix(rec['Cr'])*D).applyfunc(s.expand)
 if name=='x1_two':
  X=(2+k*k)/4;Y=(2-k*k)/(4*s.I);Zc=k;sub={u[3]:X-Y-Zc,u[5]:Y,u[6]:Zc,u[1]:Zc,u[2]:-2*X,u[4]:0,u[0]:z};subs=[(sub,[k,z])]
 else:
  sub=dict.fromkeys([u[j]for j in[1,2,4,6,7]],0);subs=[(sub|{u[0]:h*k,u[9]:h*(1-k)/2,u[5]:h*k*(1-2*k)/2},[h,k,u[3],u[8]]),(sub|{u[0]:0,u[9]:0},[u[3],u[5],u[8]])]
 for ix,(sub,vs)in enumerate(subs):
  F=F0.subs(sub,simultaneous=True).applyfunc(s.expand);dom=s.QQ_I.frac_field(*vs);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]);print(name,ix,'A3',64-rank,'H',[s.factor(s.sympify(v).subs(sub,simultaneous=True))for v in rec['H']],flush=True)
  if name=='x1_two':
   Rt=DomainMatrix.from_Matrix(F.T).convert_to(dom).rref()[0].to_Matrix()[:6,:];print('R',Rt,flush=True);Path=None
   from pathlib import Path
   Path('work/312_x1_two_candidate.json').write_text(json.dumps({'F':[[str(v)for v in row]for row in F.tolist()],'R':[[str(s.factor(v))for v in row]for row in Rt.tolist()],'sub':{str(j):str(v)for j,v in sub.items()}},indent=2)+'\n')
