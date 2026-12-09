import json,sys,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from poly_det_units import unit_det
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
q,p0,s0,u0,r,t,h,v,x,y=s.symbols('q p0 s0 u0 r t h v x y');ij=list(combinations(range(11),2))
for name,pars,points in [('N2_balanced_D0',[t,v,y],[{t:1,v:0,y:1},{t:4,v:2,y:1},{t:4,v:2,y:0}]),('N2_balanced_w0v1',[t,x],[{t:0,x:1},{t:1,x:0},{t:1,x:1}]),('N2_balanced_wv0y1',[t,x],[{t:4,x:2}])]:
 rec=json.loads(Path('work/325_'+name+'_full.json').read_text());U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);dom=s.QQ_I.poly_ring(*pars);patches=[]
 for point in points:
  M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);B=M[rows,cols];det=unit_det(B,pars,True)
  det=s.factor(det);print(name,'POINT',point,'RANK',len(cols),'MINOR',det,flush=True);patches.append({'point':{str(k):str(v)for k,v in point.items()},'constraint_rows':rows,'constraint_cols':cols,'constraint_determinant':str(det)})
 Path('work/325_'+name+'_extra_patches.json').write_text(json.dumps(patches,indent=2)+'\n')
