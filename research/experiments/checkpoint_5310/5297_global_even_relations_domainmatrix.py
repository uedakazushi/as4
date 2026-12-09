from pathlib import Path
import sys,json,time
import sympy as s
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',ctx)
A,H,C,D,f,j,p,w,x,y=s.symbols('A H C D f j p w x y');E=s.Symbol('E');sub={A:2*H*(y-2*H-C)-2*E,D:E-H*C,w:H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E};loc=dict(zip(ctx.names(),[A,H,C,D,f,j,p,w,x,y]));Q=[s.expand(s.sympify(str(q).replace('^','**'),locals=loc).subs(sub,simultaneous=True))for q in src[:15]]
even=[1,3,7,8,9,11,12];mons=[f*f,f*j,f*p,j*j,j*p,p*p];M=s.Matrix([[s.Poly(Q[k],f,j,p).coeff_monomial(m)for m in mons]for k in even]);R=s.Matrix([Q[k].subs({f:0,j:0,p:0})for k in even]);from sympy.polys.matrices import DomainMatrix
DM=DomainMatrix.from_Matrix(M.T).convert_to(s.QQ.frac_field(x,y)); KM=DM.nullspace().to_Matrix();ker=[KM[k,:].T for k in range(KM.rows)];print('EVEN_ODD_PRODUCT_MATRIX_RANK',7-len(ker),'left_nullity',len(ker),time.monotonic()-st,flush=True)
results=[]
for v in ker:
 den=s.lcm([s.fraction(a)[1]for a in v]);vv=v.applyfunc(lambda a:s.cancel(a*den));res=s.factor((vv.T*R)[0]);results.append({'weights':list(map(str,vv)),'residue':str(res)});print('PURE_EVEN_RELATION',results[-1],time.monotonic()-st,flush=True)
odd=[0,2,4,5,6,14];O=s.Matrix([[s.Poly(Q[k],f,j,p).coeff_monomial(m)for m in [f,j,p]]for k in odd]);print('ODD_MATRIX',O.tolist(),flush=True)
Path('work/5297_global_Q_even_relations.json').write_text(json.dumps({'even_indices':even,'left_kernel_residues':results,'odd_matrix':[[str(a)for a in row]for row in O.tolist()],'shifted_Q':[str(q)for q in Q],'seconds':time.monotonic()-st},indent=2)+'\n')
