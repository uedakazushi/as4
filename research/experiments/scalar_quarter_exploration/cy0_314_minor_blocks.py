import json,sympy as s,sys,time
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
rec=json.load(open('work/314_ann3_early.json'));t,v,x,w,y=s.symbols('t v x w y');pars=[t,v,x,w,y];U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);ij=list(combinations(range(11),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);point={t:0,v:1,x:0,w:0,y:1};M0=M.subs(point);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);B=M[rows,cols];B0=B.subs(point);P=(B0.inv()*B).applyfunc(s.expand);comps=P.strongly_connected_components();print('SCC_SIZES',list(map(len,comps)),flush=True);det=B0.det();dom=s.QQ_I.poly_ring(*pars)
for cc in comps:
 print('BLOCK',len(cc),flush=True);f=dom.to_sympy(DomainMatrix.from_Matrix(P[cc,cc]).convert_to(dom).det());print('DET_BLOCK',s.factor(f),flush=True);det*=f
print('FULL_MINOR',s.factor(det),flush=True);rec.update(constraint_rows=rows,constraint_cols=cols,constraint_determinant=str(s.factor(det)));Path('work/314_ann3_with_minors.json').write_text(json.dumps(rec,indent=2)+'\n')
