import json,sympy as s,sys
from itertools import combinations
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad,Y
a,b,c,d=Y;rec=json.load(open('work/307_constant.json'))[3];u=s.symbols('u:10');x,r,t,p,q,v=s.symbols('x r t p q v');sd=dict.fromkeys(u,0)|{u[0]:p,u[1]:v,u[3]:t,u[5]:q,u[6]:-2*x,u[7]:r,u[8]:x,u[9]:r};C=s.Matrix(rec['C']);CM=C.subs(sd,simultaneous=True);Zs=s.Matrix.hstack(*[tensor_quad(s.sympify(z))for z in rec['U']]);Km=s.Matrix.hstack(*K);A,B,Cc,X,Yy=s.symbols('A B Cc X Yy');G=s.Matrix([[A,X,Yy,Yy],[0,B,0,0],[0,0,Cc,0],[0,0,0,Cc]]);G2=s.kronecker_product(G,G);rows=list(Zs.T.rref()[1]);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[[4*j+k for j,k in combinations(range(4),2)],:];assert(G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);T=s.diag(PS,PK);Cp=T*CM*T.T/(A*B*Cc**2)
for j,(k,l)in enumerate(rec['selected_coordinates']):print('ACTION',j,s.factor(Cp[k,l]),flush=True)
