import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_rankone_diagonal_main_native import build_model
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from apolar_native_quadratic_filtration import Matrix
D=build_model();K=D['K'];u,A,B,tau=D['u'],D['A'],D['B'],D['tau'];a,b,c,d=Y;source=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);J=s.Matrix([[0,tau,0,0],[1,0,0,0],[0,0,0,tau],[0,0,1,0]]);Inv=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,1,0],[0,0,0,tau]]);free=[1,2,3,4,10,11,13,14,20,30,31,38];report=[]
for name,G,target in [('J',J,source),('inv',Inv,source.subs(u,1/tau-1))]:
 rr=list(target.T.rref()[1]);image=s.kronecker_product(G,G)*source;HH=(target[rr,:].inv()*image[rr,:]).applyfunc(s.cancel);assert (image-target*HH).applyfunc(s.cancel)==s.zeros(16,12);H=Matrix([[K(co) for co in row] for row in HH.tolist()],12,K);C=H*D['CM']*H.transpose();new=[C.data[PAIRS[j][0]][PAIRS[j][1]] for j in free]
 av=new[0]/new[5];bv=new[1]/new[5];tv=K(tau if name=='J' else 1/tau);dv=-(av*(bv+1)+bv*(tv*tv+tv+1)+tv*tv)/(tv**3+tv*(av+bv)-av*bv)
 assert new[2]==tv*new[5] and new[6]/new[5]==dv and new[10]/new[11]==bv
 assert all(not new[j] for j in [3,4,7,8,9]);out={'action':name,'Anew':str(s.factor(K.to_sympy(av))),'Bnew':str(s.factor(K.to_sympy(bv))),'Cnew':str(s.factor(K.to_sympy(new[5]))),'Fnew':str(s.factor(K.to_sympy(new[11])))};report.append(out);print('MAIN_FULL_ACTION',out,flush=True)
Path('work/2065_diagonal_main_full_actions.json').write_text(json.dumps(report,indent=2)+'\n')
