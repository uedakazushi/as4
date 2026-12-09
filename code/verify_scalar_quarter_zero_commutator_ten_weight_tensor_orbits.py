"""Exact tensor-orbit calculation; regularity is proved separately by the cubic-node theorem."""
import json,sympy as s
from itertools import combinations,permutations
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);pairs=list(combinations(range(4),2));u,v,e=s.symbols('u v e');weights=[tuple(w)for w in D['weights']]
def coord(t):
 z=[s.Integer(0)]*18
 for j in[3,6,7,17]:z[j]=s.Integer(1)
 for j,val in{14:t,15:2*t*t,12:2*t*t,2:-4*t**3,1:4*t**3,9:-1/(2*t*t),0:(1+8*t**4)/(2*t*t),11:2*t,5:2*t}.items():z[j]=val
 return z
def matrix(z):
 C=s.zeros(12)
 for(a,b),q in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a,b]=q;C[b,a]=-q
 return C
def action(perm,scalars):
 T=s.zeros(12)
 for j,(a,b)in enumerate(pairs):
  aa,bb=perm[a],perm[b];k=pairs.index(tuple(sorted((aa,bb))));co=scalars[a]*scalars[b];T[k,j]=co;T[k+6,j+6]=co if aa<bb else-co
 return T
Cu,Cv=matrix(coord(u)),matrix(coord(v));phi=8*u**4*v**4+u**4+v**4
P=action([1,0,3,2],[2*u*v,1,2*u**3/v,u**2/v**2]);delta=-4*u**7/v**3
for q in P*Cu*P.T-delta*Cv:
 num,den=s.cancel(q).as_numer_denom();assert s.rem(num,phi,v)==0
 # These denominators contain only nonzero u,v and rational numbers.
 pd=s.Poly(den,u,v);assert len(pd.terms())==1
Pi=action([0,1,2,3],[1,e,e**2,e**3]);Ci=matrix(coord(e*u))
for q in Pi*Cu*Pi.T-e*Ci:
 num,den=s.cancel(q).as_numer_denom();assert s.rem(num,e**4-1,e)==0
 assert len(s.Poly(den,u,e).terms())==1
# Intrinsic directed support has just two permutation stabilizers.
support={weights[j]for j,z in enumerate(coord(u))if z!=0 and weights[j]!=(1,1,1,1)}
perms=[pp for pp in permutations(range(4))if{tuple(w[pp[j]]for j in range(4))for w in support}==support]
assert perms==[(0,1,2,3),(1,0,3,2)]
# Necessity under the swap: comparing two opposite-edge cycle products forces phi=0.
c2first=-v**2/(u**2*(1+8*v**4));c2second=u**2/v**2
assert s.cancel(c2first-c2second+phi/(u**2*v**2*(1+8*v**4)))==0
x=s.Symbol('x');j=-x/(1+8*x);assert s.cancel((-j/(1+8*j))-x)==0
q=x*x/(1+8*x);assert s.cancel(j*j/(1+8*j)-q)==0
print('PASS: full144 tensor entries for both isomorphism maps;support stabilizer;two-cycle necessity;quotient involution')
(ROOT/'certificates/scalar_quarter_zero_commutator_ten_weight_tensor_orbits_certificate.json').write_text(json.dumps({'status':'PASS','tensor_orbit_equivalence':'v^4=u^4 or 8u^4v^4+u^4+v^4=0','tensor_line_stabilizer':'G_m','quotient_parameter':'x=u^4; x~ -x/(1+8x); invariant x^2/(1+8x) in k minus {0,-1/16}','limitations':['The one-dimensional dual top, proved separately for all parameters, gives quadratic-algebra necessity. AS regularity follows from the separate cubic-node theorem.']},indent=2)+'\n')
