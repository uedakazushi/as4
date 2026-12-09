import json,sys,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;r,t,v,w,x,y=s.symbols('r t v w x y');pars=[r,t,v,w,x,y];ij=list(combinations(range(11),2));U=[a*(c-b),a*(d-r*b),b*d+t*a*a,c*d+v*a*a+w*a*b,b*c+d*d+x*a*a+y*a*b];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);pts=[{r:2,t:0,v:1,w:0,x:0,y:1},{r:2,t:3,v:5,w:7,x:11,y:13}]
for pt in pts:
 M0=M.subs(pt).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);print('NUMERIC_DIM',55-len(cols),pt,flush=True)
# The common-factor kernel depends only on r, so avoid a six-variable nullspace.
selected=[k for k,(j,l)in enumerate(ij)if j not in[2,3,4]and l not in[2,3,4]];small=M[:,selected];N0=DomainMatrix.from_Matrix(small).convert_to(s.QQ_I.poly_ring(r)).nullspace().to_Matrix();print('SMALL_KERNEL',N0.rows,flush=True);N0=s.Matrix.vstack(*[(N0.row(j)/s.gcd_list(list(N0.row(j)))).applyfunc(s.cancel)for j in range(N0.rows)]);N=s.zeros(N0.rows,55)
for j,k in enumerate(selected):N[:,k]=N0[:,j]
assert N.rows==1 and(M*N.T).applyfunc(s.expand)==s.zeros(256,1);point=pts[0];M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);assert len(cols)==54;rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[k for k in range(55)if k not in cols];N=(N[:,free].inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(q)for q in N]);N=(den*N).applyfunc(s.expand);dom=s.QQ_I.poly_ring(*pars);BM=M[rows,cols];B0=BM.subs(point).applyfunc(s.expand);T=(B0.inv()*BM).applyfunc(s.expand);ccs=T.strongly_connected_components();print('BLOCKS',list(map(len,ccs)),flush=True);rec={'U':list(map(str,U)),'N':[[str(q)for q in row]for row in N.tolist()],'kernel_pivot':free,'kernel_determinant':str(den),'constraint_rows':rows,'constraint_cols':cols,'sample_point':{str(k):str(v)for k,v in point.items()}};Path('work/321_targeted_partial.json').write_text(json.dumps(rec,indent=2)+'\n');value=dom.to_sympy(DomainMatrix.from_Matrix(B0).convert_to(dom).det())
for ix in ccs:
 if len(ix)>1:print('DET_BLOCK',len(ix),flush=True)
 value*=dom.to_sympy(DomainMatrix.from_Matrix(T[ix,ix]).convert_to(dom).det())
print('MINOR',s.factor(value),flush=True);rec['constraint_determinant']=str(s.factor(value));Path('work/321_targeted_full.json').write_text(json.dumps(rec,indent=2)+'\n')
