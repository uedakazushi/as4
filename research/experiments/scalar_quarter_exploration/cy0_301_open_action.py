import json,sympy as s,sys
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('work/301_line_k3.json'))[5];u=s.symbols('u:12');C=s.Matrix(r['C']);U=list(map(s.sympify,r['U']));Zs=s.Matrix.hstack(*map(tensor_quad,U));Km=s.Matrix.hstack(*K);rows=list(Zs.T.rref()[1]);kr=[4*j+k for j,k in combinations(range(4),2)];x,z,e=s.symbols('x z e');G=s.eye(4);G[0,2]=x;G[0,3]=z;G[3,2]=e;G2=s.kronecker_product(G,G);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[kr,:];assert G2*Zs==Zs*PS;T=s.diag(PS,PK);Cn=C.subs({u[1]:0,u[11]:0,u[8]:1});Ct=(T*Cn*T.T).applyfunc(s.expand)
for j,(a,b)in enumerate(r['selected_coordinates']):print(str(u[j]),'->',s.factor(Ct[a,b]))
