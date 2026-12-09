"""Explicit full-flag curve and exact filtered rank-six elimination."""
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM

def coordinates(z):
 x=-2*(z+1)/(z*(z+2));a=z*z-2
 return [s.Integer(1),z*z/a,s.Integer(1),x,-2*(z+1)**2*a/(z*z*(z+2)**2),x/2,2/a,s.Integer(1),x,-a/(z*z),s.Rational(1,2),2*a*a/(z*z*(z+2)**2),(3*z+4)*a*a/(z**3*(z+2)**2),s.Integer(0),-2*(z+1)*(2*z+3)*a*a/(z**3*(z+2)**3)]

def boundary_coordinates(eps=1):
 return [1,1,1,0,-2,0,0,eps,0,1-2*eps,1-s.Rational(eps,2),2*eps,1+2*eps,1-eps,-4*eps]

def matrix(D,coords):return D['matrix'].subs(dict(zip(D['symbols'],coords))).applyfunc(s.cancel)

def filtered_elimination(D):
 v=D['symbols'];su={v[0]:s.Integer(1),v[2]:s.Integer(1),v[1]:v[6]+1};C=D['matrix'].subs(su);X=[0,1,2,6,7,9];Y=[3,4,8,10,11];A=C.extract(X,X);AI=DM.from_Matrix(A).convert_to(s.QQ.frac_field(v[6])).inv().to_Matrix();assert(A*AI-s.eye(6)).applyfunc(s.cancel)==s.zeros(6)
 mid=[v[j]for j in(4,9,11,13)];high=[v[12],v[14]];CY=C.extract(Y,Y);rhs=C.extract(Y,X)*AI*C.extract(X,Y);pairs=[(j,k)for j in range(5)for k in range(j+1,5)];linear=s.Matrix([[s.diff(CY[j,k],q)for q in mid]for j,k in pairs]);rr=linear.T.rref()[1];assert len(rr)==4;sol=(linear[list(rr),:].inv()*s.Matrix([rhs[j,k]for j,k in pairs])[list(rr),:]).applyfunc(s.cancel);solutions=dict(zip(mid,sol));eq=[s.cancel(CY[j,k].subs(solutions)-rhs[j,k])for j,k in pairs];CZ=C.extract(Y,[5]);target=(C.extract(Y,X)*AI*C.extract(X,[5])).subs(solutions).applyfunc(s.cancel);lin=s.Matrix([[s.diff(CZ[j],q)for q in high]for j in range(5)]);rr=lin.T.rref()[1];assert len(rr)==2;sol=(lin[list(rr),:].inv()*target[list(rr),:]).applyfunc(s.cancel);solutions.update(zip(high,sol));eq +=[s.cancel(CZ[j].subs(solutions)-target[j])for j in range(5)];polys=[s.expand(q.as_numer_denom()[0])for q in eq if q!=0];pf=s.cancel(D['pfaffian'].as_expr().subs(su).subs(solutions));return C,solutions,polys,pf

def cover_points(z,t):
 g=z*(z+2)/(z*z-2);points=[s.eye(4)[:,j]for j in range(3)]
 for eps,sign in((1,1),(-1,-1),(1,-1),(-1,1)):
  a=z+1-eps*s.I;N=-((1+eps*s.I)*z*z+(1+2*eps*s.I)*z-1+eps*s.I)+sign*(1+eps*s.I)*t;y=N/a;points.append(s.Matrix([1,-(z+1-eps*s.I)/z-(1-eps*s.I)*y/z,y,eps*s.I*g]))
 return points

COVER_SUBSETS={58:(0,1,2,3),44:(1,2,3),53:(2,5,6),45:(1,2,4),47:(1,3,6),15:(1,3),20:(2,4),17:(1,5),22:(2,6),3:(2,),2:(1,)}
COVER_TABLE={58:(44,0,58),44:(15,2,53),53:(22,5,45),45:(20,1,47),47:(15,6,44),15:(2,3,20),20:(3,4,17),17:(2,5,22),22:(3,6,15),3:(0,2,3),2:(0,1,2)}
