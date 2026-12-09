import json,sys,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
r,t,h,v,x,y=s.symbols('r t h v x y');ij=list(combinations(range(11),2))
for name,pars,points in [('rnonzero_K0_shifted',[r,h,x,y],[{r:2,h:-1,x:1,y:0}]),('rnonzero_w0A1',[r,t,x],[{r:2,t:-1,x:0},{r:2,t:0,x:1}]),('rnonzero_wAy0',[r,t],[{r:2,t:-s.Rational(1,4)}])]:
 rec=json.loads(Path('work/321_'+name+'_full.json').read_text());U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);dom=s.QQ_I.poly_ring(*pars);patches=[]
 for point in points:
  M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);B=M[rows,cols];B0=B.subs(point).applyfunc(s.expand);T=(B0.inv()*B).applyfunc(s.expand);det=dom.to_sympy(DomainMatrix.from_Matrix(B0).convert_to(dom).det())
  for ix in T.strongly_connected_components():det*=dom.to_sympy(DomainMatrix.from_Matrix(T[ix,ix]).convert_to(dom).det())
  det=s.factor(det);print(name,'POINT',point,'RANK',len(cols),'MINOR',det,flush=True);patches.append({'point':{str(k):str(v)for k,v in point.items()},'constraint_rows':rows,'constraint_cols':cols,'constraint_determinant':str(det)})
 Path('work/321_'+name+'_patches.json').write_text(json.dumps(patches,indent=2)+'\n')
