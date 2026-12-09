import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,X,A,B,C=s.symbols('t u v w x y X A B C')
def CBD(t,u,v,x,y):return[a*c,a*(b+d),c*c+t*a*a+u*a*b,d*d+v*a*a,b*c+x*a*a+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*c,a*(b+d),c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*c+x*a*a+y*a*b],CBD(t-u*w/2,u,v-w*w/4,x-y*w/2,y),{b:b-w*a/2,d:d+w*a/2})==1
assert space(CBD(t,u,v,x,y),CBD(t,u,v,x-X*t,y-X*u),{b:b+X*c})==1
space(CBD(t,u,v,x,y),CBD(A*A*t/C**2,A*B*u/C**2,A*A*v/B**2,A*A*x/(B*C),A*y/C),{a:A*a,b:B*b,c:C*c,d:B*d})
weights=[[2,0,-2],[1,1,-2],[2,-2,0],[2,-1,-1],[1,0,-1]]
for ix in [(0,1),(1,2),(1,3),(0,2),(3,4),(2,4),(2,3)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert [s.expand(f.subs({a:1,c:0,d:-b}))for f in CBD(t,u,v,x,y)[2:]]==[t+u*b,b*b+v,x+y*b]
print('ALL_CBD_GRAPH_ACTIONS_AND_TORUS_COVER_PASS')
