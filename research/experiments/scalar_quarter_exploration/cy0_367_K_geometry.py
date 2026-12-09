import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,z,A,B,C=s.symbols('t u v w x y z A B C')
def K(u,w,y,z):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b+z*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,Q.cols);assert s.cancel(T.det())!=0;return s.factor(T.det())
full=[a*a,a*(c+d),c*c+u*a*b+v*a*d,d*d+w*a*b+x*a*d,b*(c+d)+y*a*b+z*a*d]
assert space(full,K(u,w,y+(v-x)/2,z),{c:c+v*a/2,d:d-x*a/2})==1
space(K(u,w,y,z),K(A*B*u/C**2,A*B*w/C**2,A*y/C,A*z/B),{a:A*a,b:B*b,c:C*c,d:C*d})
for ii in [(0,1),(0,2),(1,2)]:assert s.Matrix([[1,1,-2],[1,0,-1],[1,-1,0]])[list(ii),:].rank()==2
P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in K(1,t,0,0)]);Q=s.Matrix.hstack(*map(tensor_quad,[a*a,c*c,a*b]));T=s.Matrix([[1,0,0,0,0],[0,0,1,1,0],[0,0,1,t,0]]);assert Q*T==P and s.expand(T[:,[0,2,3]].det()-(t-1))==0
P0=P.subs(t,1);Q0=s.Matrix.hstack(*map(tensor_quad,[a*a,c*c+a*b]));T0=s.Matrix([[1,0,0,0,0],[0,0,1,1,0]]);assert Q0*T0==P0 and T0[:,[0,2]].det()==1
Pc=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in K(1,1,0,1)]);Qc=s.Matrix.hstack(*map(tensor_quad,[a*a,a*c,c*c+a*b]));Tc=s.Matrix([[1,0,0,0,0],[0,0,0,0,-1],[0,0,1,1,0]]);assert Qc*Tc==Pc and Tc[:,[0,4,2]].det()==-1
Pf=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in K(0,0,0,1)]);Qf=s.Matrix.hstack(*map(tensor_quad,[a*a,a*c,c*c]));Tf=s.Matrix([[1,0,0,0,0],[0,0,0,0,-1],[0,0,1,1,0]]);assert Qf*Tf==Pf and Tf[:,[0,4,2]].det()==-1
print('K_FLAG_ALL_NORMALIZATIONS_AND_D0_PENCIL_C_F_REDUCTIONS_PASS')
