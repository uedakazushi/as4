import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};E=s.Matrix([s.sympify(e,locals=ns)for e in D['E'].values()]);J=E.jacobian(z)
for name,m in[('generic',s.Integer(2)),('special',(1+s.I)/s.sqrt(2))]:
 u=-(1-s.I)*(m+s.I/m);v=(1+s.I)*(m-s.I/m)/2;su={zz:0 for zz in z};su.update({z[0]:1,z[17]:1,z[4]:-v,z[8]:v,z[11]:u,z[5]:u/4,z[10]:u/4,z[14]:v});M=J.subs(su).applyfunc(s.simplify);N=M.nullspace();print(name,'RANK',18-len(N),'EXTRA_REPEAT_DIRECTIONS',[j for j,w in enumerate(D['weights'])if tuple(w)!=(1,1,1,1)and j not in[0,17]and any(n[j]!=0 for n in N)],flush=True)
