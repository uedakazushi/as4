from pathlib import Path
import sympy as sp,json
u,z,Y=sp.symbols('u z Y');g=(u-7)*z*z+u*(2*u-5)*z+u*(u*u-7*u+9);cubic=u*(4*u-7)*(u-4);expr=sp.expand((2*(u-7)*z+u*(2*u-5))**2-9*cubic);assert sp.expand(expr-4*(u-7)*g)==0
zz=(3*Y-u*(2*u-5))/(2*(u-7));num=sp.together(g.subs(z,zz)).as_numer_denom()[0];assert sp.rem(sp.Poly(num,Y),sp.Poly(Y*Y-cubic,Y)).is_zero
assert sp.gcd(cubic,sp.diff(cubic,u))==1
bad=sp.rem(sp.Poly(g.subs(z,(5-u)/2),u),sp.Poly(u*u-8*u+25,u)).as_expr();assert bad==0
assert sp.rem(sp.Poly(((2*(u-7)*z+u*(2*u-5))/3).subs(z,(5-u)/2)-5*(u-4),u),sp.Poly(u*u-8*u+25,u)).is_zero
assert g.subs({u:1,z:-1})==g.subs({u:4,z:2})==0
assert ((2*(u-7)*z+u*(2*u-5))/3).subs({u:1,z:-1})==3
# The finite and infinite u=7 branches map to Y=21,-21 respectively.
assert sp.cancel(-2*u*(u*u-7*u+9)/(3*Y+u*(2*u-5))).subs({u:7,Y:21})==-1
lam=sp.Rational(7,16);j=sp.factor(256*(1-lam+lam**2)**3/(lam**2*(1-lam)**2));assert j==sp.Rational(7189057,3969)
r={'status':'EXACT_CLASS_CURVE_ELLIPTIC_ISOMORPHISM_ONLY_AS_SUFFICIENCY_PENDING','equation':'Y^2=u(4u-7)(u-4)','j':str(j),'removed_projective_elliptic_points':['infinity','(1,3)','(4,0)','u²-8u+25=0,Y=5(u-4) (two points)'],'inverse_projective_charts':['[f:z]=[2(u-7):3Y-u(2u-5)]','[f:z]=[3Y+u(2u-5):-2u(u²-7u+9)]'],'u7_branches':{'finite_[1:-1]':'Y=21','infinite_[0:1]':'Y=-21'},'full_axis_AS_sufficiency_still_pending':True};Path('work/4129_elliptic_axis_geometry.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
