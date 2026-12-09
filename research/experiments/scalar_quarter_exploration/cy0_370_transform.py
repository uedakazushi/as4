import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,X,A,C=s.symbols('t u v w x y X A C')
def V(t,v,w,x,y):return[a*(c-d),a*(b+c+d),c*c+t*a*a,d*d+v*a*a+w*a*c,b*(c+d)+x*a*a+y*a*c]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
full=[a*(c-d),a*(b+c+d),c*c+t*a*a+u*a*c,d*d+v*a*a+w*a*c,b*(c+d)+x*a*a+y*a*c]
assert space(full,V(t-u*u/4,v+u*u/4-w*u/2,w-u,x-u*u-y*u/2,y+4*u),{c:c-u*a/2,d:d-u*a/2,b:b+u*a})==1
assert space(V(t,v,w,x,y),V(t,v,w,x+X*(v-t),y+X*w),{b:b+X*(c-d)})==1
space(V(t,v,w,x,y),V(A*A*t/C**2,A*A*v/C**2,A*w/C,A*A*x/C**2,A*y/C),{a:A*a,b:C*b,c:C*c,d:C*d})
assert [s.expand(f.subs({a:1,b:-2*c,d:c}))for f in V(t,v,w,x,y)[2:]]==[c*c+t,c*c+v+w*c,-4*c*c+x+y*c]
# Subtract first equation from second, and add four times the first to the third.
assert s.expand((c*c+v+w*c)-(c*c+t))==v-t+w*c
assert s.expand((-4*c*c+x+y*c)+4*(c*c+t))==x+4*t+y*c
print('MIXED_FLAG_NORMALIZATION_ACTIONS_AND_BASE_EQUATIONS_PASS')
