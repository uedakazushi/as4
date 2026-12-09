import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,X,Z,A,C,D=s.symbols('t u v w x y X Z A C D')
def BC(t,u,v,w,x):return[a*b,a*c,c*c+t*a*a+u*a*d,c*d+v*a*a+w*a*d,b*c+d*d+x*a*a]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[1,2,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*c,c*c+t*a*a+u*a*d,c*d+v*a*a+w*a*d,b*c+d*d+x*a*a+y*a*d],BC(t-u*y/2,u,v-w*y/2,w,x-y*y/4),{d:d-y*a/2})==1
h=u*(X*X-Z)-2*X*w;new=[t-u*h/2,u,v-X*t-(w-X*u)*h/2,w-X*u,x-2*X*v+(X*X-Z)*t-h*h/4]
# Compose the plane change, then d -> d-h*a/2 in every resulting expression.
assert space(BC(t,u,v,w,x),BC(*new),{c:c,d:d+X*c-h*a/2,b:b+Z*c})==1
space(BC(t,u,v,w,x),BC(A*A*t/C**2,A*D*u/C**2,A*A*v/(C*D),A*w/C,A*A*x/D**2),{a:A*a,c:C*c,d:D*d,b:D*D*b/C})
print('BC_ACTION_PASS')
sub={X:w/u,Z:-(w*w+2*t)/(u*u)};expected=[0,u,v-w*t/u,0,x-2*w*v/u+(2*w*w*t+t*t)/(u*u)];assert all(s.cancel(s.sympify(e).subs(sub,simultaneous=True)-f)==0 for e,f in zip(new,expected));print('BC_U_NONZERO_NORMALIZATION_PASS')
