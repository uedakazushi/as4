import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,A,B,C,D=s.symbols('t u v w x y A B C D')
def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*d,c*c+t*a*a+u*a*c,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c],BD(t-u*u/4,v-w*u/2,w,x-y*u/2,y),{c:c-u*a/2})==1
space(BD(t,v,w,x,y),BD(A*A*t/C**2,A*A*v/D**2,A*C*w/D**2,A*A*x/(B*C),A*y/B),{a:A*a,b:B*b,c:C*c,d:D*d})
weights=[[2,0,-2,0],[2,0,0,-2],[1,0,1,-2],[2,-1,-1,0],[1,-1,0,0]]
for ix in [(0,2,4),(0,2,3),(0,1,4),(0,1,3),(0,4),(0,3),(1,2,4),(1,2,3),(2,3,4),(1,3,4),(3,4)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert [s.expand(f.subs({a:1,b:0,d:0}))for f in BD(t,v,w,x,y)[2:]]==[c*c+t,v+w*c,x+y*c]
print('BD_TORUS_NORMALIZATION_PASS;NO_FLAG_CHANGING_SHEAR_USED')
