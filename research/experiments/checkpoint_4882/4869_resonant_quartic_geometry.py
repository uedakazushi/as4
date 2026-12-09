from pathlib import Path
import sys,json,time
import sympy as S
sys.path.insert(0,str(Path('code').resolve()))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
st=time.monotonic();x,y=S.symbols('x y');G=8*x**3-x*x*y*y-70*x*y+8*y**3+343;J=S.groebner([G,S.diff(G,x),S.diff(G,y)],x,y,domain=S.QQ);assert list(J)==[x-y*y/7,y**3-343]
Hessian=S.det(S.hessian(G,(x,y))).subs({x:7,y:7});assert Hessian==-14112
X,Y,Z=S.symbols('X Y Z');hom=-X*X*Y*Y+8*X**3*Z+8*Y**3*Z-70*X*Y*Z*Z+343*Z**4;assert hom.subs(Z,1)==G.subs({x:X,y:Y});assert S.diff(hom,Z).subs({X:1,Y:0,Z:0})==8 and S.diff(hom,Z).subs({X:0,Y:1,Z:0})==8
hs=S.Symbol('h');F=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(F,2);h=K(F(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;xx=alpha*h*h+(1+delta)/h;yy=(1+alpha)*h+delta/h**2;den=8*xx*xx-xx*yy*yy-7*yy;assert den;assert(1+delta)*(7*xx-yy*yy)/den==h
hp=alpha*h;ap=delta;dp=alpha;assert ap*hp*hp+(1+dp)/hp==xx and(1+ap)*hp+dp/hp**2==yy
assert not(8*xx**3-xx*xx*yy*yy-70*xx*yy+8*yy**3+343)
report={'status':'PASS_EXACT_RESONANT_PLANE_QUARTIC_PARAMETRIZATION_INVERSE_AND_THREE_ORDINARY_NODES','G':str(G),'constant_extension':'r^2=2,alpha=3+2r,delta=3-2r','parameterization':{'x':'alpha*h^2+(1+delta)/h','y':'(1+alpha)*h+delta/h^2'},'inverse':'h=(1+delta)*(7*x-y^2)/(8*x^2-x*y^2-7*y)','inverse_denominator_nonzero_as_function':True,'opposite_marked_component_same_coefficient_curve':'(r,h) -> (-r,alpha*h)','homogeneous_degree4_map':'[H:T] -> [alpha*H^4+(1+delta)*H*T^3 : (1+alpha)*H^3*T+delta*T^4 : H^2*T^2]','homogeneous_map_basepoint_free_argument':'If H*T nonzero then last coordinate nonzero. At H=0 second coordinate delta*T^4 nonzero; at T=0 first coordinate alpha*H^4 nonzero. Inverse gives generic degree1, hence image degree4 equals G; geometrically irreducible and P1 normalization.','affine_singular_ideal_exact_reduced_Groebner_basis':[str(p)for p in J],'affine_nodes':'(x,y)=(7*zeta,7*zeta^2),zeta^3=1','Hessian_determinant_at_7_7':str(Hessian),'two_infinite_points_smooth':True,'all_closed_AS_sufficiency_or_exhaustion_proved':False,'seconds':time.monotonic()-st};Path('work/4869_resonant_quartic_geometry_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
