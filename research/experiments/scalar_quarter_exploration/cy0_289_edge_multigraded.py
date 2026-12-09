import json,sys,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
j=next(r for r in json.load(open('work/286_adapted_small_supports.json'))if r['case']=='edge');u=s.symbols('u:12');sub={u[k]:0 for k in[1,3,5,6,8,9]};C=s.Matrix(j['C']).subs(sub);D=s.diag(*([1]*5+[s.I]*6));B=(D*C*D).applyfunc(s.expand);a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K);F=Z*B
Ac=F.extract([2,6],[1,3]);Bc=F.extract([8,9],[1,3]);Ad=F.extract([3,7],[0,2]);Bd=F.extract([12,13],[0,2]);eq=u[2]*u[4]+2*u[0]*u[7]-2*u[4]*u[10]-2*u[2]*u[11]-4*u[10]*u[11]
for name,M in [('Ac',Ac),('Bc',Bc),('Ad',Ad),('Bd',Bd)]:print(name,M,'det',s.factor(M.det()),flush=True)
print('cd column',F[:,5].T,flush=True)
Path('work/289_edge_multigraded.json').write_text(json.dumps({'B':B.tolist(),'constraint':str(eq),'Ac':Ac.tolist(),'Bc':Bc.tolist(),'Ad':Ad.tolist(),'Bd':Bd.tolist(),'cd_column':list(F[:,5])},indent=2,default=str)+'\n')
