import sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;p0,q0=s.symbols('p0 q0')
def V(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*(c+d)+x*a*a+y*a*b]
def restriction(U,change,target):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(change,simultaneous=True)))for f in U]);Q=s.Matrix.hstack(*map(tensor_quad,target));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);return T
for name,U,Q in [('C',V(0,1,1,1,0,q0),[a*a,a*c,c*c+a*b]),('D',V(p0,0,p0+1,0,0,q0),[a*a,a*c,c*c])]:
 T=restriction(U,{d:-c-q0*a},Q);m1=s.expand(T[:,[0,1,2]].det());m2=s.expand(T[:,[0,2,3]].det());assert m1==q0 and m2==q0*q0+1 and s.expand(m2-q0*m1)==1;print('ALL_PARAMETER_PLANE_REDUCTION_PASS',name)
T=restriction(V(0,1,0,1,1,q0),{d:-c-q0*a},[a*a,a*c,c*c+a*b]);assert T[:,[4,0,2]].det()==1
T=restriction(V(1,0,1,0,0,q0),{d:-c-q0*a},[a*a,a*c,c*c]);assert s.expand(T[:,[0,1,2]].det())==q0
T=restriction(V(1,0,1,0,0,0),{d:-c},[a*c,c*c+a*a]);assert T[:,[0,2]].det()==1
for U in [V(1,0,1,0,1,0),V(0,0,0,0,1,0)]:
 T=restriction(U,{d:-c},[a*a,a*c,c*c]);assert T[:,[4,0,2]].det()==1
print('CD_C_D_E_F_G_H_GEOMETRIC_REDUCTIONS_PASS')
