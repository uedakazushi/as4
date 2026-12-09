import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;k,t,u,v,w,x,y,A,B,C=s.symbols('k t u v w x y A B C')
def V(k,t,u,v,x,y):return[a*b,a*(c+k*d),c*c+t*a*a+u*a*d,d*d+v*a*a,b*(c+d)+x*a*a+y*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
full=[a*b,a*(c+k*d),c*c+t*a*a+u*a*d,d*d+v*a*a+w*a*d,b*(c+d)+x*a*a+y*a*d]
assert space(full,V(k,t+k*k*w*w/4-u*w/2,u-k*k*w,v-w*w/4,x-y*w/2,y),{c:c+k*w*a/2,d:d-w*a/2})==1
space(V(k,t,u,v,x,y),V(k,A*A*t/C**2,A*u/C,A*A*v/C**2,A*A*x/(B*C),A*y/B),{a:A*a,b:B*b,c:C*c,d:C*d})
weights=[[1,0],[1,-1],[2,-1],[2,0]] # u,y,x,t or v in A/C,B/C.
for pair in [(0,1),(0,2),(3,1),(3,2),(2,1)]:assert s.Matrix([weights[j]for j in pair]).rank()==2
assert [s.expand(f.subs({a:1,b:0,c:-k*d}))for f in V(k,t,u,v,x,y)[2:]]==[k*k*d*d+t+u*d,d*d+v,x+y*d]
assert s.expand((k*k*d*d+t+u*d)-k*k*(d*d+v))==t-k*k*v+u*d
print('DIRECTION_FLAG_ALL_GRAPH_NORMALIZATIONS_WEIGHTS_AND_BASE_EQUATIONS_PASS')
