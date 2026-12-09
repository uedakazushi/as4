import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
t,k=s.symbols('t k');ij=list(combinations(range(11),2))
for name,pars,points in [('pencil_y0',[t,k],[{t:1,k:0},{t:0,k:1}]),('zero_q0',[t],[{t:0}])]:
 rec=json.load(open('work/314_'+name+'.json'));U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij]);N=s.Matrix(rec['N']);dom=s.QQ_I.poly_ring(*pars);patch=[]
 for point in points:
  N0=N.subs(point).applyfunc(s.expand);piv=list(DomainMatrix.from_Matrix(N0).convert_to(s.QQ_I).rref()[1]);print(name,point,'N_RANK',len(piv),flush=True);assert len(piv)==5;ndet=s.factor(dom.to_sympy(DomainMatrix.from_Matrix(N[:,piv]).convert_to(dom).det()));M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);mdet=s.factor(dom.to_sympy(DomainMatrix.from_Matrix(M[rows,cols]).convert_to(dom).det()));print('MINORS',ndet,mdet,flush=True);patch.append({'kernel_pivot':piv,'kernel_determinant':str(ndet),'constraint_rows':rows,'constraint_cols':cols,'constraint_determinant':str(mdet)})
 rec['patches']=patch;Path('work/314_'+name+'_patches.json').write_text(json.dumps(rec,indent=2)+'\n')
