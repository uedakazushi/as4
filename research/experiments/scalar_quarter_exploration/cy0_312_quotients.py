import json,sympy as s,sys
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
for name in ['x1_one','x1_two','x0_zero_one','x0_zero_two']:
 rec=json.load(open('work/312_'+name+'_pf.json'));u=s.symbols('u:'+str(len(rec['N'])));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F=(Z*D*s.Matrix(rec['Cr'])*D).applyfunc(s.expand)
 if name=='x1_one':sub={u[6]:0,u[3]:u[4]/2,u[1]:0}
 elif name=='x1_two':sub={u[4]:0,u[2]:-2*u[3]-2*u[5]-2*u[6],u[1]:u[6]}
 elif name=='x0_zero_one':sub=dict.fromkeys([u[j]for j in[1,3,4,6,7,8]],0)
 else:sub=dict.fromkeys([u[j]for j in[1,2,4,6,7]],0)
 print(name,'AB,BA,BB',F[[1,4,5],:].subs(sub,simultaneous=True).applyfunc(s.expand)==s.zeros(3,11),flush=True)
