import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,X,L,M,r,A,C,D=s.symbols('t u v w x y X L M r A C D')
def U(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,c*d+v*a*a+w*a*b,b*c+d*d+x*a*a+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[2,3,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space(U(t,u,v,w,x,y),U(t,u,v-X*t,w-X*u,x-L*v+(L*X-M)*t,y-L*w+(L*X-M)*u),{c:c,d:d+X*c,b:b+(L-2*X)*d+(M-X*X)*c})==1
assert space(U(t,u,v,w,x,y),U(t+r*u,u,v+r*w,w,x+r*y,y),{b:b+r*a})==1
space(U(t,u,v,w,x,y),U(A*A*t/C**2,A*D*D*u/C**3,A*A*v/(C*D),A*D*w/C**2,A*A*x/D**2,A*y/C),{a:A*a,c:C*c,d:D*d,b:D*D*b/C})
print('ALL_GRAPH_ACTIONS_PASS')
# Entire remaining one-parameter family reduces to the square-containing C net.
ell=c+L*a;src=U(L*L,0,0,0,0,1);Z=s.Matrix.hstack(*map(tensor_quad,src));assert Z.row_join(tensor_quad(ell*ell)).rank()==5
res=[s.expand(f.subs(c,-L*a))for f in src];Q=[a*a,a*d,(1-L)*a*b+d*d];P=s.Matrix.hstack(*map(tensor_quad,res));R=s.Matrix.hstack(*map(tensor_quad,Q));assert R.row_join(P).rank()==3
print('UNIFORM_SQUARE_PLANE_REDUCTION_PASS')
