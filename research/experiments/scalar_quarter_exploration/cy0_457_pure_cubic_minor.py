import json,sys,sympy as s
from pathlib import Path
sys.path.insert(0,'code');from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(v,locals=ns)for v in row]for row in D['C']]);t,w,l=s.symbols('t w l');pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];Z=s.Matrix.hstack(*[tensor_quad(Y[j]*Y[k])for j,k in pairs],*[s.I*v for v in K]);e=s.eye(4)
for sign in[1,-1]:
 ii=sign*s.I;su={zz:0 for zz in z};su.update({z[0]:1,z[1]:1,z[2]:1,z[3]:l,z[10]:t,z[14]:w,z[11]:-2*ii*w,z[8]:-2*ii*t,z[5]:ii*(t-w),z[4]:-2*(t+w)});cc=C.subs(su);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.cancel);F=Z*cc*Z.T;wv=s.Matrix(256,1,list(F));Q=s.Matrix.hstack(*[wv[64*j:64*(j+1),0]for j in range(4)]);delta,eps,eta,theta=Th[0,1],Th[0,2],Th[0,3],Th[0,4]
 if sign==1:pp=[s.kronecker_product(e[:,1],e[:,0],e[:,2]+delta*e[:,1]),s.kronecker_product(e[:,1],e[:,0],e[:,3]+eps*e[:,1]),s.kronecker_product(e[:,2]+eta*e[:,0],e[:,1],e[:,0]),s.kronecker_product(e[:,3]+theta*e[:,0],e[:,1],e[:,0])]
 else:pp=[s.kronecker_product(e[:,2]-delta*e[:,1],e[:,0],e[:,1]),s.kronecker_product(e[:,3]-eps*e[:,1],e[:,0],e[:,1]),s.kronecker_product(e[:,0],e[:,1],e[:,2]-eta*e[:,0]),s.kronecker_product(e[:,0],e[:,1],e[:,3]-theta*e[:,0])]
 T=Q.row_join(s.Matrix.hstack(*pp));Tn=T.subs({t:1,w:2,l:2});cols=list(Tn.rref()[1]);rows=list(Tn[:,cols].T.rref()[1]);det=s.factor(T[rows,cols].det());print('SIGN',sign,'RANK',len(cols),'ROWS',rows,'COLS',cols,'DET',det,flush=True);Path(f'work/457_pure_cubic_minor_{sign}.json').write_text(json.dumps({'rows':rows,'columns':cols,'determinant':str(det)},indent=2)+'\n')
