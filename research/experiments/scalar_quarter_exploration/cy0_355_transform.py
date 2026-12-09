import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,u,v,w,x,y,X,L,A,B,C,D=s.symbols('t u v w x y X L A B C D')
def CD(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*c+x*a*a+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space(CD(t,u,v,w,x,y),CD(t,u,v,w,x-X*t,y-X*u),{b:b+X*c})==1
assert space(CD(t,u,v,w,x,y),CD(t+L*u,u,v+L*w,w,x+L*y,y),{b:b+L*a})==1
space(CD(t,u,v,w,x,y),CD(A*A*t/C**2,A*B*u/C**2,A*A*v/D**2,A*B*w/D**2,A*A*x/(B*C),A*y/C),{a:A*a,b:B*b,c:C*c,d:D*d})
weights=[[2,0,-2,0],[1,1,-2,0],[2,0,0,-2],[1,1,0,-2],[2,-1,-1,0],[1,0,-1,0]]
for ix in [(1,2,4),(1,2,3),(1,4,3),(0,3),(0,2),(3,4,5),(2,5),(2,4)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert s.Matrix(weights[0])==2*s.Matrix(weights[5])
# Off-plane equations a=1 force c=d=0, hence T+bB=0.
assert [s.expand(f.subs({a:1,c:0,d:0}))for f in CD(t,u,v,w,x,y)[2:]]==[t+u*b,v+w*b,x+y*b]
# Geometric changes at all factors omitted from the rational full-kernel charts.
fat=[a*a,a*d,d*d]
curv=[a*a,a*d,d*d+a*b]
for name,tt,vv,xx in [('R0',1,0,0),('R1',1,1,0),('H01',0,0,1),('H11',0,1,1)]:
 U=CD(tt,0,vv,0,xx,0);polys=[s.expand(f.subs(c,0))for f in U];P=s.Matrix.hstack(*map(tensor_quad,polys));Q=s.Matrix.hstack(*map(tensor_quad,fat));assert P.rank()==3 and Q.row_join(P).rank()==3
for k in [-1,1]:
 for ww in [0,1]:
  for vv in ([0,1]if ww==0 else[0]):
   U=CD(1,0,vv,ww,0,k);polys=[s.expand(f.subs(c,-k*a))for f in U];P=s.Matrix.hstack(*map(tensor_quad,polys));Q=s.Matrix.hstack(*map(tensor_quad,curv if ww else fat));assert P.rank()==3 and Q.row_join(P).rank()==3
print('ALL_CD_ACTIONS_WEIGHTS_AND_BOUNDARY_REDUCTIONS_PASS')
