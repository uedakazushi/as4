import json,sympy as s
from pathlib import Path
from itertools import combinations
src=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));pairs=list(combinations(range(12),2));N=s.Matrix(src['squarefree_full_cyclic_kernel']).T;cc=s.symbols('c:18');B=s.zeros(12)
for val,(i,j)in zip(N*s.Matrix(cc),pairs):B[i,j]=val;B[j,i]=-val
spairs=list(combinations(range(1,6),2));SS=s.Matrix([B[i,j]for i,j in spairs]).jacobian(cc);piv=list(SS.rref()[1]);free=[j for j in range(18)if j not in piv];assert len(piv)==10 and len(free)==8
z=s.symbols('z:10');vv=s.symbols('v:8');CV=s.zeros(18,1);sol=SS[:,piv].inv()*(s.Matrix(z)-SS[:,free]*s.Matrix(vv))
for i,j in enumerate(piv):CV[j]=sol[i]
for i,j in enumerate(free):CV[j]=vv[i]
B0=B.subs(dict(zip(cc,CV)),simultaneous=True);y=s.symbols('y');h=[1,1,1,1,1,y]+[0]*6;eq=s.Matrix(list(s.Matrix([h])*B0));L=eq.jacobian(vv);rows=list(L.subs(y,1).T.rref()[1]);assert len(rows)==8;Q=L[rows,:];det=s.factor(Q.det());rhs=-eq.subs(dict.fromkeys(vv,0));values=(Q.inv()*rhs[rows,:]).applyfunc(s.cancel);B1=B0.subs(dict(zip(vv,values)),simultaneous=True).applyfunc(s.cancel);cons=s.Matrix(list(s.Matrix([h])*B1)).applyfunc(s.cancel);print('8minor',det,flush=True)
lin=s.Matrix([z[4]+z[1]+z[2]+z[5]+y*z[3]-y*z[9],z[6]+z[9],z[8]+z[3]]);coef=cons.jacobian([z[4],z[6],z[8]]);assert(cons-coef*lin).applyfunc(s.cancel)==s.zeros(12,1);rows3=list(coef.subs(y,2).T.rref()[1]);det3=s.factor(coef[rows3,:].det());print('3minor',det3,flush=True)
sub={z[4]:-z[1]-z[2]-z[5]-y*z[3]+y*z[9],z[6]:-z[9],z[8]:-z[3]};B12=B1.subs(sub,simultaneous=True).applyfunc(s.cancel);B11=B12[1:,1:];E=s.Matrix.vstack(s.Matrix([[-1,-1,-1,-1,-y]]),s.eye(5));T=s.diag(E,s.eye(6));assert(B12-T*B11*T.T).applyfunc(s.cancel)==s.zeros(12);D=s.diag(*([1]*5+[-s.I]*6));C=(4*(y-1)*D*B11*D).applyfunc(s.cancel);assert all(s.denom(v)==1 for v in C)
Path('work/292_full_diagonal_kernel.json').write_text(json.dumps({'C':C.tolist(),'B11':B11.tolist(),'eight_minor':str(det),'eight_minor_rows':rows,'three_minor':str(det3),'three_minor_rows':rows3,'constraints':list(map(str,lin))},indent=2,default=str)+'\n');print('FULL_DIAGONAL_KERNEL_PASS',flush=True)
