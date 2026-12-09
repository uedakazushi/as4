import sympy as s,json,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
u=s.symbols('xi:10');a,b,c,d=Y
for tail,sub in [('T_cd0',{u[7]:0,u[8]:0,u[9]:0}),('C_cd10_first',{u[6]:0,u[8]:0,u[9]:0}),('C_cd10_second',{u[6]:0,u[8]:0,u[5]:-u[3]*u[9]/u[2]}),('C_cd11',{u[5]:0,u[6]:0})]:
 file='C_cd10'if tail.startswith('C_cd10')else tail;rec=json.loads(Path('work/343_one_pencil_'+file+'_pf.json').read_text());U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);C=s.Matrix(rec['Cr']);F=(Z*s.diag(*([1]*5+[s.I]*6))*C);F=F.subs(sub,simultaneous=True).applyfunc(s.cancel);print('MODEL',tail,flush=True)
 for k in range(11):
  vals=[(str(Y[j//4])+str(Y[j%4]),s.factor(v))for j,v in enumerate(F[:,k])if v!=0]
  print('COL',k,vals,flush=True)
