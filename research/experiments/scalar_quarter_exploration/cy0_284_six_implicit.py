import json,itertools,sympy as s
from pathlib import Path
src=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));pairs=list(itertools.combinations(range(12),2));N=s.Matrix(src['squarefree_full_cyclic_kernel']).T;cc=s.symbols('c:18');B=s.zeros(12)
for val,(i,j)in zip(N*s.Matrix(cc),pairs):B[i,j]=val;B[j,i]=-val
spairs=list(itertools.combinations(range(1,6),2));C=s.Matrix([B[i,j]for i,j in spairs]).jacobian(cc);piv=list(C.rref()[1]);free=[i for i in range(18)if i not in piv];assert len(piv)==10 and len(free)==8
z=s.symbols('z:10');v=s.symbols('v:8');cv=s.zeros(18,1);sol=C[:,piv].inv()*(s.Matrix(z)-C[:,free]*s.Matrix(v))
for i,j in enumerate(piv):cv[j]=sol[i]
for i,j in enumerate(free):cv[j]=v[i]
BB=B.subs(dict(zip(cc,cv)),simultaneous=True);x,y=s.symbols('x y');h=[1,1,1,1,x,y]+[0]*6;eq=s.Matrix(list(s.Matrix([h])*BB));L=eq.jacobian(v);LL=L.subs({x:1,y:1});rows=list(LL.T.rref()[1]);assert len(rows)==8
Q=L[rows,:];det=s.factor(Q.det());print('selected8minor',det,flush=True);rhs=-eq.subs(dict.fromkeys(v,0));vv=(Q.inv()*rhs[rows,:]).applyfunc(s.cancel);constraints=(eq.subs(dict(zip(v,vv)),simultaneous=True)).applyfunc(s.factor);Bfinal=BB.subs(dict(zip(v,vv)),simultaneous=True).applyfunc(s.cancel)
print('constraints',list(constraints),flush=True);print('denominators',sorted(set(str(s.factor(s.denom(q)))for q in Bfinal if q)),flush=True)
Path('work/284_six_implicit.json').write_text(json.dumps({'S_upper_pairs':[(i-1,j-1)for i,j in spairs],'constant_minor':str(det),'B12':Bfinal.tolist(),'constraints':list(map(str,constraints)),'SS_free_variables':list(map(str,z))},indent=2,default=str)+'\n')
