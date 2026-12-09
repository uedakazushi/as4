import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;x,y,z=s.symbols('x y z')
for name,U,pars,point in [('outside',[a*b,a*c,a*d,b*b-c*c+a*a,b*b-d*d+z*a*a],[z],{z:2}),('tangent',[a*a,a*(c-x*b),a*(d-y*b),b*b-c*c,b*b-d*d],[x,y],{x:2,y:3})]:
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);ij=list(combinations(range(11),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);M0=M.subs(point);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);assert len(cols)==len(rows)==48;DM=DomainMatrix.from_Matrix(M[rows,cols]).convert_to(s.QQ_I.poly_ring(*pars));det=DM.det().as_expr();print(name,s.factor(det),flush=True);Path('work/306_'+name+'_constraint_minor.json').write_text(json.dumps({'rows':rows,'cols':cols,'det':str(s.factor(det))},indent=2)+'\n')
