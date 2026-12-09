import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from itertools import combinations
a,b,c,d=Y;t,u,v,w,x,y,z,X,A,B,C,D=s.symbols('t u v w x y z X A B C D')
def SB(v,w,z):return[a*a,a*b,c*c+v*a*d,d*d+w*a*c,b*c+z*a*d]
def SC(u,v,w,z):return[a*a,a*c,c*c+u*a*b+v*a*d,d*d+w*a*b,b*c+z*a*d]
def SD(u,w,x,y):return[a*a,a*d,c*c+u*a*b,d*d+w*a*b+x*a*c,b*c+y*a*b]
def SCD(u,w,y):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*c+y*a*b]
def SBD(v,w,z):return[a*a,a*(b+d),c*c+v*a*d,d*d+w*a*c,b*c+z*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
full1=lambda ell:[a*a,a*ell,c*c+u*a*c+v*a*d,d*d+w*a*c+x*a*d,b*c+y*a*c+z*a*d]
full2=lambda ell:[a*a,a*ell,c*c+u*a*b+v*a*d,d*d+w*a*b+x*a*d,b*c+y*a*b+z*a*d]
full3=lambda ell:[a*a,a*ell,c*c+u*a*b+v*a*c,d*d+w*a*b+x*a*c,b*c+y*a*b+z*a*c]
for src,tgt,ch in [(full1(b),SB(v,w,z),{c:c-u*a/2,d:d-x*a/2,b:b-y*a}),(full2(c),SC(u,v,w,z),{c:c-y*a,d:d-x*a/2}),(full3(d),SD(u,w,x,y-v/2),{c:c-v*a/2,b:b-z*a}),(full3(c+d),SCD(u,w,y-v/2),{c:c-v*a/2,d:d+x*a/2,b:b-z*a}),(full1(b+d),SBD(v,w,z+u/2),{c:c-u*a/2,d:d-x*a/2,b:b-y*a})]:assert space(src,tgt,ch)==1
assert space(SC(u,v,w,z),SC(u,v,w,z-X*v),{b:b+X*c,c:c+X*u*a})==1
ch={c:c-u*X*a/2,b:b+X*c+(u*X*X/2-y*X)*a};assert space(SD(u,w,x,y),SD(u,w,x+w*X,y-3*u*X/2),ch)==1
ch[d]=d+w*X*a/2;assert space(SCD(u,w,y),SCD(u,w,y-3*u*X/2),ch)==1
for src,tgt,ch in [(SB(v,w,z),SB(A*D*v/C**2,A*C*w/D**2,A*D*z/(B*C)),{a:A*a,b:B*b,c:C*c,d:D*d}),(SC(u,v,w,z),SC(A*B*u/C**2,A*D*v/C**2,A*B*w/D**2,A*D*z/(B*C)),{a:A*a,b:B*b,c:C*c,d:D*d}),(SD(u,w,x,y),SD(A*B*u/C**2,A*B*w/D**2,A*C*x/D**2,A*y/C),{a:A*a,b:B*b,c:C*c,d:D*d}),(SCD(u,w,y),SCD(A*B*u/C**2,A*B*w/C**2,A*y/C),{a:A*a,b:B*b,c:C*c,d:C*d}),(SBD(v,w,z),SBD(A*B*v/C**2,A*C*w/B**2,A*z/C),{a:A*a,b:B*b,c:C*c,d:B*d})]:space(src,tgt,ch)
# The diagonal characters used to set any indicated nonzero entries equal to one.
weights={'SB':[[1,0,-2,1],[1,0,1,-2],[1,-1,-1,1]],'SC':[[1,1,-2,0],[1,0,-2,1],[1,1,0,-2],[1,-1,-1,1]],'SD':[[1,1,-2,0],[1,1,0,-2],[1,0,1,-2],[1,0,-1,0]],'SCD':[[1,1,-2],[1,1,-2],[1,0,-1]],'SBD':[[1,1,-2],[1,-2,1],[1,0,-1]]}
for name,choices in [('SB',[(0,1,2)]),('SC',[(0,1,2),(0,2,3)]),('SD',[(0,1,2),(1,3),(2,3)]),('SCD',[(0,),(1,2)]),('SBD',[(0,1),(0,2),(1,2)])]:
 for ix in choices:assert s.Matrix([weights[name][j]for j in ix]).rank()==len(ix)
print('ALL_GRAPH_TRANSFORMS_AND_TORUS_COVER_PASS')
