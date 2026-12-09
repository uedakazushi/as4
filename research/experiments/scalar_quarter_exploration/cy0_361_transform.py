import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;k,u,v,w,x,y,z,A,B,C,X=s.symbols('k u v w x y z A B C X')
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,Q.cols);assert s.cancel(T.det())!=0;return s.factor(T.det())
P=[c*c,d*d,b*(c+d)];space(P,P,{b:B*b+X*(c-d),c:C*c,d:C*d});space(P,P,{c:d,d:c})
def full(k,u,v,w,x,y,z):return[a*a,a*(c+k*d),c*c+u*a*b+v*a*d,d*d+w*a*b+x*a*d,b*(c+d)+y*a*b+z*a*d]
def LL(k,u,w,y):return[a*a,a*(c+k*d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b]
def CC(u,v,w):return[a*a,a*c,c*c+u*a*b+v*a*d,d*d+w*a*b,b*(c+d)]
def KK(u,w,y,z):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b+z*a*d]
assert space(full(k,u,v,w,x,y,z),LL(k,u,w,y+v/(2*k)-x/2),{c:c+v*a/(2*k),d:d-x*a/2,b:b-z*a/(1-k)})==1
assert space(full(0,u,v,w,x,y,z),CC(u,v,w),{c:c+(-y+x/2)*a,d:d-x*a/2,b:b-z*a})==1
assert space(full(1,u,v,w,x,y,z),KK(u,w,y+(v-x)/2,z),{c:c+v*a/2,d:d-x*a/2})==1
def BF(ell,u,v,w,x,y,z):return[a*a,a*ell,c*c+u*a*c+v*a*d,d*d+w*a*c+x*a*d,b*(c+d)+y*a*c+z*a*d]
def BB(ell,v,w,z):return[a*a,a*ell,c*c+v*a*d,d*d+w*a*c,b*(c+d)+z*a*d]
assert space(BF(b,u,v,w,x,y,z),BB(b,v,w,z-y),{c:c-u*a/2,d:d-x*a/2,b:b-y*a})==1
assert space(BF(b+c+d,u,v,w,x,y,z),BB(b+c+d,v,w,z-y),{c:c-u*a/2,d:d-x*a/2,b:b-(y+(u+x)/2)*a})==1
space(LL(k,u,w,y),LL(k,A*B*u/C**2,A*B*w/C**2,A*y/C),{a:A*a,b:B*b,c:C*c,d:C*d})
space(CC(u,v,w),CC(A*B*u/C**2,A*v/C,A*B*w/C**2),{a:A*a,b:B*b,c:C*c,d:C*d})
space(KK(u,w,y,z),KK(A*B*u/C**2,A*B*w/C**2,A*y/C,A*z/B),{a:A*a,b:B*b,c:C*c,d:C*d})
space(BB(b,v,w,z),BB(b,A*v/C,A*w/C,A*z/B),{a:A*a,b:B*b,c:C*c,d:C*d})
space(BB(b+c+d,v,w,z),BB(b+c+d,A*v/C,A*w/C,A*z/C),{a:A*a,b:C*b,c:C*c,d:C*d})
weights=[[1,1,-2],[1,0,-1],[1,-1,0]]
for i,j in [(0,1),(0,2),(1,2)]:assert s.Matrix([weights[i],weights[j]]).rank()==2
print('D1_SQUARE_GRAPH_NORMALIZATIONS_AND_STABILIZER_PASS')
print('LIMITATION:32 initial generic kernels need every minor-zero boundary and nonzero-H analysis;not a D1 AS classification.')
