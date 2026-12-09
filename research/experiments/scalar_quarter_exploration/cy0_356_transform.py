import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,X,A,B,C,D=s.symbols('t u v w x y X A B C D')
def BC(t,u,v,x,y):return[a*b,a*c,c*c+t*a*a+u*a*d,d*d+v*a*a,b*c+x*a*a+y*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*c,c*c+t*a*a+u*a*d,d*d+v*a*a+w*a*d,b*c+x*a*a+y*a*d],BC(t-u*w/2,u,v-w*w/4,x-y*w/2,y),{d:d-w*a/2})==1
assert space(BC(t,u,v,x,y),BC(t,u,v,x-X*t,y-X*u),{b:b+X*c})==1
space(BC(t,u,v,x,y),BC(A*A*t/C**2,A*D*u/C**2,A*A*v/D**2,A*A*x/(B*C),A*D*y/(B*C)),{a:A*a,b:B*b,c:C*c,d:D*d})
weights=[[2,0,-2,0],[1,0,-2,1],[2,0,0,-2],[2,-1,-1,0],[1,-1,-1,1]]
for ix in [(0,1,3),(1,2,3),(0,2,4),(3,4),(2,4),(2,3)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert [s.expand(f.subs({a:1,b:0,c:0}))for f in BC(t,u,v,x,y)[2:]]==[t+u*d,d*d+v,x+y*d]
print('ALL_BC_GRAPH_ACTIONS_AND_WEIGHTS_PASS')
