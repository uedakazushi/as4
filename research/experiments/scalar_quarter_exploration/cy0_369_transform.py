import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,X,L,A,B,C=s.symbols('t u v w x y X L A B C')
def V(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*(c+d)+x*a*a+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space(V(t,u,v,w,x,y),V(t,u,v,w,x+X*(v-t),y+X*(w-u)),{b:b+X*(c-d)})==1
assert space(V(t,u,v,w,x,y),V(t+L*u,u,v+L*w,w,x+L*y,y),{b:b+L*a})==1
space(V(t,u,v,w,x,y),V(A*A*t/C**2,A*B*u/C**2,A*A*v/C**2,A*B*w/C**2,A*A*x/(B*C),A*y/C),{a:A*a,b:B*b,c:C*c,d:C*d})
D=v-t;E=w-u;afterX=[t,u,v,w,x-y*D/E,0];afterXL=[t-D*u/E,u,v-D*w/E,w,x-y*D/E,0];assert s.cancel(afterXL[2]-afterXL[0])==0
# E=0,D!=0,u!=0:first L=-t/u then X=-(x-t*y/u)/D.
assert space(V(t,u,v,u,x,y),V(0,u,v-t,u,0,y),{b:b-t*a/u-(x-t*y/u)*(c-d)/(v-t)})==1
# E=D=0,u!=0.
assert space(V(t,u,t,u,x,y),V(0,u,0,u,x-t*y/u,y),{b:b-t*a/u})==1
# E=D=u=0,y!=0.
assert space(V(t,0,t,0,x,y),V(t,0,t,0,0,y),{b:b-x*a/y})==1
weights=[[1,1],[2,0],[2,-1],[1,0]] # E or u,t or D,x,y in A/C,B/C coordinates.
for pair in [(0,1),(0,2),(1,2)]:assert s.Matrix([weights[j]for j in pair]).rank()==2
assert [s.expand(f.subs({a:1,c:0,d:0}))for f in V(t,u,v,w,x,y)[2:]]==[t+u*b,v+w*b,x+y*b]
print('CD_FLAG_ACTIONS_NORMALIZATION_AND_NINE_MODEL_COVER_PASS')
