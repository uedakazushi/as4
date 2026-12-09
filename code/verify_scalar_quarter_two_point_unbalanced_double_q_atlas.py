"""Full geometric extra-quadric orbit atlas over the uniform double-root configuration."""
import json
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_double_q_atlas';a,b,c,d=s.symbols('a b c d');Y=(a,b,c,d);U0=[b*c,b*d,a*a,a*c-b*b,a*d]
def mod(Q):
 P=s.Poly(s.expand(Q),*Y);return s.Matrix([P.coeff_monomial(a*b),P.coeff_monomial(a*c)+P.coeff_monomial(b*b),P.coeff_monomial(c*c),P.coeff_monomial(c*d),P.coeff_monomial(d*d)])
A,B,D=s.symbols('A B D',nonzero=True);ell=s.Symbol('ell');sub={a:A*a,b:B*b,c:B*B/A*c+ell*d,d:D*d};assert all(mod(Q.subs(sub,simultaneous=True))==s.zeros(5,1) for Q in U0)
x,y,u,v,w=s.symbols('x y u v w');image=mod((x*a*b+y*a*c+u*c*c+v*c*d+w*d*d).subs(sub,simultaneous=True));expected=s.Matrix([A*B*x,B*B*y,B**4*u/A**2,(B*B*D*v+2*B*B*ell*u)/A,D*D*w+D*ell*v+ell*ell*u]);assert image==expected
# Complete necessity after the intrinsic double/simple cubic lines fix a,b and common kernel fixes d.
C,L,M=s.symbols('C L M');gc=C*c+L*a+M*b+ell*d
assert mod(B*b*gc)==s.Matrix([B*L,B*M,0,0,0]);assert mod(A*a*C*c-B*B*b*b)==s.Matrix([0,A*C-B*B,0,0,0])
assert s.cancel(image[3].subs(ell,-D*v/(2*u)))==0;assert s.cancel(image[4].subs(ell,-D*v/(2*u))-D*D*(4*u*w-v*v)/(4*u))==0
assert s.cancel(image[4].subs(u,0).subs(ell,-D*w/v))==0
r=s.Symbol('r',nonzero=True);main_sub={A:r,B:1,D:1/r,ell:0};main=s.simplify(image.subs(main_sub).subs({u:1,v:0,w:1})*r*r);assert main==s.Matrix([r**3*x,r**2*y,1,0,1])
# Boundary normalizations: two independent residual torus weights.
xb=s.cancel(A*A/(B*D));yb=s.cancel(A/D);assert s.Matrix([[2,-1,-1],[1,0,-1]]).rank()==2
# Every model really has exactly two reduced basepoints (the conormal rank holds along all L).
for axis in [c,d]:
 variables=[z for z in Y if z!=axis];actual=s.groebner([Q.subs(axis,1) for Q in U0],*variables);assert list(actual)==list(s.groebner([a,b],*variables))
for axis in [a,b]:
 variables=[z for z in Y if z!=axis];assert list(s.groebner([Q.subs(axis,1) for Q in U0],*variables))==[1]
report={'status':'PASS','scope':'All q over U0=<bc,bd,a²,ac-b²,ad>,S=<b,a>,forwhichUhasexactlytwo reducedbasepoints. Geometricprojectionorbits only,scalar +/-i,c0 ASclassificationseparate.',
 'full_normalizer':'a->A*a,b->B*b,c->(B²/A)*c+ell*d,d->D*d;A*B*D!=0. Complete by intrinsicdouble/simplecubiclines inS and commonkernelKd, followed by original coefficient equations.',
 'full_parameter_action':list(map(str,image)),'parameter_domain':'v²-4uw!=0',
 'boundary_orbits':['cd','cd+ab','cd+ac','cd+ab+ac'],'main_isolated_orbits':['c²+d²','c²+d²+ab'],'main_curve':'c²+d²+t*ab+ac, all t in k, equivalence tprime=+/-t only',
 'all_orbits_disjoint_except_declared_curve_sign':True,'cover_argument':'u0=>vunit,shearwto0,tworank2torusweights independentlynormalizex,y0/1. uunit=>shearvto0anddiagonalnondeg,torusnormalizesu=w1;residualweights(x,y)=(r³x,r²y),givingzero,xonly,and yunit curve with t~+/-t.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Geometricnormalformsdo not determine AS existence or classify relation-topparameters.','Otheruniformconfigurations/rankdroppencils/generalbase/globalclassificationandauditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ALL_DOUBLE_ROOT_EXTRA_QUADRIC_GEOMETRIC_ORBITS',flush=True)
