import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,L,A,C,D,r,ss=s.symbols('t u v w x y L A C D r ss')
def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,c*d+v*a*a+w*a*c,b*c+d*d+x*a*a+y*a*c]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[1,3,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*d,c*c+t*a*a+u*a*c,c*d+v*a*a+w*a*c,b*c+d*d+x*a*a+y*a*c],BD(t-u*u/4,v-w*u/2,w,x-y*u/2,y),{c:c-u*a/2})==1
assert space(BD(t,v,w,x,y),BD(t,v,w,x-L*v,y-L*w),{b:b+L*d})==1
space(BD(t,v,w,x,y),BD(A*A*t/C**2,A*A*v/(C*D),A*w/D,A*A*x/D**2,A*C*y/D**2),{a:A*a,c:C*c,d:D*d,b:D*D*b/C})
print('BD_GRAPH_ACTIONS_PASS')
# Effective torus variables r=A/C,ss=C/D.
weights=[r*r*t,r*r*ss*v,r*ss*w,r*r*ss*ss*x,r*ss*ss*y]
canon=[t,v,w,x-y*v/w,0];scaled=[r*r*canon[0],r*r*ss*canon[1],r*ss*canon[2],r*r*ss*ss*canon[3],0]
expected=[t*w*w/(v*v),1,1,(x-y*v/w)/(w*w),0]
assert all(s.cancel(s.sympify(e).subs({r:w/v,ss:v/(w*w)},simultaneous=True)-f)==0 for e,f in zip(scaled,expected))
print('BD_WV_NONZERO_NORMALIZATION_PASS')
