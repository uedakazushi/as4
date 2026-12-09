"""Exact curve identities; these do not assert equivalence of AS algebras."""
from pathlib import Path
import sympy as s,json
u,Y,x,y=s.symbols('u Y x y');F=Y**2-u*(4*u-7)*(u-4)
# Explicit mutually inverse transformations, including the point at infinity.
x0=u-2;y0=(Y-u+2)/2
G=y*y+x*y-x**3+4*x+1
assert s.expand(4*G.subs({x:x0,y:y0})-F)==0
assert s.expand(F.subs({u:x+2,Y:2*y+x})-4*G)==0
# Minimal-model invariants, derived directly from the Weierstrass coefficients.
a1,a2,a3,a4,a6=1,0,0,-4,-1
b2=a1*a1+4*a2;b4=2*a4+a1*a3;b6=a3*a3+4*a6
b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
c4=b2*b2-24*b4;c6=-b2**3+36*b2*b4-216*b6
Delta=-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6
assert (c4,c6,Delta)==(193,575,3969)
j=s.Rational(c4**3,Delta);assert j==s.Rational(7189057,3969)
# iota=T-P, T=(4,0); it is a regular involution on the smooth completion.
iu=(4*u-7)/(u-4);iy=9*Y/(u-4)**2
assert s.cancel(F.subs({u:iu,Y:iy},simultaneous=True)-81*F/(u-4)**4)==0
assert s.cancel(iu.subs(u,iu)-u)==0
assert s.cancel(9*iy/(iu-4)**2-Y)==0
# Deletion divisor: O, A=(1,3), T=(4,0), P_+,P_-.
P=(4+3*s.I,15*s.I);Pb=(4-3*s.I,-15*s.I);A=(s.Integer(1),s.Integer(3));T=(s.Integer(4),s.Integer(0));O=None
for a,b in [P,Pb,A,T]:assert s.expand(F.subs({u:a,Y:b}))==0
# Group law in the isomorphic model v^2=u^3-23u^2/4+7u, v=Y/2.
def plus(p,q):
 if p is None:return q
 if q is None:return p
 a,b=p;c,d=q
 if s.simplify(a-c)==0:
  if s.simplify(b+d)==0:return None
  slope=s.cancel((12*a*a-46*a+28)/(4*b))
 else:slope=s.cancel((d-b)/(2*(c-a)))
 aa=s.simplify(slope*slope+s.Rational(23,4)-a-c)
 bb=s.simplify(2*slope*(a-aa)-b)
 assert s.simplify(F.subs({u:aa,Y:bb}))==0
 return aa,bb
assert plus(A,A)==T and plus(P,Pb)==T
D=[O,A,T,P,Pb]
def neg(p):return None if p is None else(p[0],-p[1])
def equal(p,q):
 if p is None or q is None:return p is q
 return all(s.simplify(a-b)==0 for a,b in zip(p,q))
def in_D(p):return any(equal(p,q)for q in D)
survivors=[]
for sign in [1,-1]:
 for Q in D:
  image=[plus(Q,p if sign==1 else neg(p))for p in D]
  if all(in_D(p)for p in image):survivors.append((sign,Q))
assert survivors==[(1,None),(-1,T)],survivors
# Since j != 0,1728, every geometric curve automorphism is P -> Q +/- P.
# An automorphism of the punctured smooth curve extends to its completion.
# The ten possible maps (Q=image of O in D) have thus all been checked.
assert j not in [0,1728]
result={'status':'PASS_EXACT_CURVE_IDENTITIES_AND_DELETION_DIVISOR_STABILIZER',
 'source':'completed claim672 mixed-axis isomorphism-class parameter curve, one Nakayama sign',
 'minimal_model':'y^2+x*y=x^3-4*x-1','forward':{'x':'u-2','y':'(Y-u+2)/2'},
 'inverse':{'u':'x+2','Y':'2*y+x'},'c4':c4,'c6':c6,'discriminant':Delta,'j':str(j),
 'external_identification':{'source':'https://www.lmfdb.org/EllipticCurve/Q/21/a/5','retrieved_UTC':'2026-11-02','LMFDB_label':'21.a5','Cremona_label':'21a1','modular_curve_model':'X_0(21)','scope':'external identification of the explicitly verified Weierstrass model'},
 'deleted_points':['O','(1,3)','(4,0)','(4+3i,15i)','(4-3i,-15i)'],
 'geometric_automorphism_group_of_punctured_parameter_curve':'C2',
 'nontrivial_involution':['(4u-7)/(u-4)','9Y/(u-4)^2'],
 'ten_possible_maps_checked':10,
 'limitations':['No universal moduli property asserted.','No algebra isomorphism, Zhang twist equivalence, or derived equivalence follows from this curve automorphism.','No new AS-existence or global-exhaustion claim.','Mordell-Weil rank and rational-point exhaustion are not independently proved here.']}
Path('work/4183_mixed_axis_parameter_curve.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,ensure_ascii=False,indent=2))
