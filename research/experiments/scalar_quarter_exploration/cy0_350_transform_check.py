import sys,sympy as s
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;u,v,w,x,y,z,X,Y0,Z,A,B,C,D,L=s.symbols('u v w x y z X Y0 Z A B C D L')
def Sb(v,w,x):return[a*a,a*b,c*c+v*a*d,c*d+w*a*c+x*a*d,b*c+d*d]
def Sc(u,v,w,x):return[a*a,a*c,c*c+u*a*b+v*a*d,c*d+w*a*b+x*a*d,b*c+d*d]
def Sd(u,w,y):return[a*a,a*d,c*c+u*a*b,c*d+w*a*b,b*c+d*d+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[0,1 if tgt[1]==a*b else 2 if tgt[1]==a*c else 3,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
AA=-v*X/2;BB=X*x-v*X*X/2;CC=2*X*w+2*x*X*X-v*X**3
print('SbX',space(Sb(v,w,x),Sb(v,w+2*x*X-3*v*X*X/2,x-3*v*X/2),{c:c+AA*a,d:d+X*c+(BB+X*AA)*a,b:b+CC*a}))
AA=Y0*w+Z*u;BB=(Y0*x+w*Y0**2+Z*v+u*Y0*Z)/2
print('ScYZ',space(Sc(u,v,w,x),Sc(u,v+u*Y0,w,x+2*w*Y0+u*Z),{b:b+Y0*d+Z*c+(Y0*BB+Z*AA)*a,c:c+AA*a,d:d+BB*a}))
AA=2*X*w-X*X*u;BB=X*x-X*X*v/2
print('ScX',space(Sc(u,v,w,x),Sc(u,v,w-X*u,x+X*(2*w-v)-X*X*u),{c:c+AA*a,d:d+X*c+(BB+X*AA)*a}))
print('SdY',space(Sd(u,w,y),Sd(u,w,y-Y0*w),{b:b+Y0*d}))
print('SdZ',space(Sd(u,w,y),Sd(u,w,y-3*u*Z/2),{c:c-u*Z*a/2,d:d-w*Z*a,b:b+Z*c+(u*Z*Z/2-y*Z)*a}))
