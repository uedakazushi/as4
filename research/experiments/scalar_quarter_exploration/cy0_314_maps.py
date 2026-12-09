import json,sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,k=s.symbols('t k')
def pencil(t,k,y):return[a*(b-c),a*(b-d),b*c+t*a*a,b*d+(t+k)*a*a+a*b,c*d+(t+k*y)*a*a+y*a*b]
def zl(t,q):return[a*(b-c),a*(b-d),b*c+t*a*a,b*d+(t+1)*a*a,c*d+(t+q)*a*a]
G=s.Matrix([[-1,s.Rational(1,2),s.Rational(1,2),s.Rational(1,2)],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
G0=s.Matrix([[s.I,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
for U,V,P in[(pencil(t,k,0),pencil(t+k-s.Rational(1,4),s.Rational(1,2)-k,1),G),(zl(t,1),zl(-t-1,0),G0)]:
 Z=s.Matrix.hstack(*map(tensor_quad,U));ZT=s.Matrix.hstack(*map(tensor_quad,V));rows=list(ZT.subs({t:0,k:0}).T.rref()[1]);T=(ZT[rows,:].inv()*(s.kronecker_product(P,P)*Z)[rows,:]).applyfunc(s.cancel);assert(ZT*T-s.kronecker_product(P,P)*Z).applyfunc(s.expand)==s.zeros(16,5);assert s.expand(T.det())!=0 and not s.expand(T.det()).free_symbols;print('MAP_PASS','detG',P.det(),'detT',s.factor(T.det()),flush=True)
assert G**2==s.eye(4);assert s.expand((t+k-s.Rational(1,4))+(s.Rational(1,2)-k)**2)==t+k*k
