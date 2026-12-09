"""Exact normalizations for the alpha stratum with smooth leading cubic.
The proof supplies coverage; computations verify universal Taylor identities,
all flex-frame candidates in two examples, and the actual AS3 rank criterion.
"""
from pathlib import Path
from itertools import combinations, combinations_with_replacement, permutations, product
import json
import sympy as sp
from verify_cy_three_commutators_reduction import degree_four_matrix

x,y,z,a=sp.symbols('x y z a');X=sp.Matrix([x,y,z])
MON2=[x*x,x*y,x*z,y*y,y*z,z*z]
MON3=[sp.prod(X[i] for i in w) for w in combinations_with_replacement(range(3),3)]


def coeff(p,monomials):
 return sp.Matrix([sp.Poly(sp.expand(p),*X).coeff_monomial(m) for m in monomials])


def directional(p,v):
 return sp.expand(sum(v[i]*sp.diff(p,X[i]) for i in range(3)))


def normalize_translation(F,Q,R):
 J=sp.Matrix.hstack(*[coeff(sp.diff(F,t),MON2) for t in X])
 pivots=tuple(J.T.rref()[1]);assert len(pivots)==3
 v=-J[list(pivots),:].inv()*coeff(Q,MON2)[list(pivots),:]
 Qn=sp.expand(Q+directional(F,v))
 Rn=sp.expand(R+directional(Q,v)+directional(directional(F,v),v)/2)
 assert all(coeff(Qn,MON2)[i]==0 for i in pivots)
 return Qn,Rn,v,pivots


def quotient_relations(F,gamma):
 R=sp.zeros(9,3)
 for col in range(3):
  p=sp.Poly(sp.diff(F,X[col]),*X)
  for i in range(3):
   R[4*i,col]=-p.coeff_monomial(X[i]**2)
   for j in range(i+1,3):R[3*i+j,col]=R[3*j+i,col]=-p.coeff_monomial(X[i]*X[j])/2
  i,j=[(1,2),(2,0),(0,1)][col];R[3*i+j,col]+=gamma;R[3*j+i,col]-=gamma
 return R


def exact_flex_frames(k,gamma):
 """Enumerate over QQ[zeta]/(zeta^2+zeta+1), with no numerical tolerance."""
 K=sp.QQ.alg_field_from_poly(sp.Poly(sp.Symbol('w')**2+sp.Symbol('w')+1))
 zero,one=K.zero,K.one;zz=K.unit
 def cv(t):return K.convert(t)
 def dot(u,v):return sum((p*q for p,q in zip(u,v)),zero)
 def cross(u,v):return (u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
 def det(M):return dot(M[0],cross(M[1],M[2]))
 def mm(A,B):return tuple(tuple(dot(row,col) for col in zip(*B)) for row in A)
 def mv(M,p):return tuple(dot(row,p) for row in M)
 def inv(M):
  d=det(M);cs=(cross(M[1],M[2]),cross(M[2],M[0]),cross(M[0],M[1]))
  return tuple(tuple(cs[j][i]/d for j in range(3)) for i in range(3))
 def key(p):
  t=next(c for c in p if c);return tuple(c/t for c in p)
 def frame(ps):
  B=tuple(zip(*ps[:3]))
  if not det(B):return None
  t=mv(inv(B),ps[3])
  if not all(t):return None
  return tuple(tuple(B[i][j]*t[j] for j in range(3)) for i in range(3))
 roots=[one,zz,zz**2]
 points=[key(p) for t in roots for p in [(zero,one,-t),(one,zero,-t),(one,-t,zero)]]
 assert len(set(points))==9
 cubic=lambda p:p[0]**3+p[1]**3+p[2]**3+cv(k)*p[0]*p[1]*p[2]
 for p in points:
  assert not cubic(p)
  HH=((6*p[0],cv(k)*p[2],cv(k)*p[1]),(cv(k)*p[2],6*p[1],cv(k)*p[0]),(cv(k)*p[1],cv(k)*p[0],6*p[2]))
  assert not det(HH)
 source=next(B for ps in permutations(points,4) if (B:=frame(ps)) is not None)
 invsource=inv(source);pkeys=set(points);valid=0;set_maps=0;cubic_maps=[];oriented=[]
 words=list(combinations_with_replacement(range(3),3))
 base=[cv(1 if len(set(w))==1 else k if len(set(w))==3 else 0) for w in words]
 # Explicit coefficient expansion of sum of cubes + k times product.
 def transformed(M):
  answer=[]
  for w in words:
   orderings=set(permutations(w));v=zero
   for order in orderings:
    v+=sum((M[i][order[0]]*M[i][order[1]]*M[i][order[2]] for i in range(3)),zero)
    v+=cv(k)*M[0][order[0]]*M[1][order[1]]*M[2][order[2]]
   answer.append(v)
  return answer
 for ps in permutations(points,4):
  B=frame(ps)
  if B is None:continue
  valid+=1;M=mm(B,invsource)
  if {key(mv(M,p)) for p in points}!=pkeys:continue
  set_maps+=1;v=transformed(M);scale=v[0]
  if not scale or v!=[scale*c for c in base]:continue
  cubic_maps.append(M)
  if not gamma or scale==det(M):oriented.append(M)
 assert set_maps==216
 assert len(cubic_maps)==(54 if k==0 else 18)
 assert len(oriented)==(9 if gamma else len(cubic_maps))
 return {'k':k,'gamma':gamma,'field':'QQ[zeta]/(zeta^2+zeta+1)','ordered_frame_bound':3024,
         'valid_frames':valid,'flex_configuration_maps':set_maps,'cubic_maps':len(cubic_maps),
         'maps_compatible_with_gamma':len(oriented)}


def main():
 root=Path(__file__).resolve().parents[1]
 fs=sp.symbols('f:10');qs=sp.symbols('q:6');rs=sp.symbols('l:3');v=sp.Matrix(sp.symbols('v:3'));t=sp.Symbol('t')
 F=sum(c*m for c,m in zip(fs,MON3));Q=sum(c*m for c,m in zip(qs,MON2));R=sum(c*m for c,m in zip(rs,X))
 H=F+a*Q+a*a*R
 actual=sp.Poly(sp.expand(H.subs({a:t*a,**dict(zip(X,X+a*v))},simultaneous=True)),a)
 assert sp.expand(actual.nth(0)-F)==0
 assert sp.expand(actual.nth(1)-t*Q-directional(F,v))==0
 assert sp.expand(actual.nth(2)-t*t*R-t*directional(Q,v)-directional(directional(F,v),v)/2)==0
 cases=[]
 for k,g,rank in [(0,0,57),(0,1,66),(3,0,66),(3,1,66)]:
  F0=x**3+y**3+z**3+k*x*y*z
  qn,rn,v0,piv=normalize_translation(F0,Q,R)
  rebuilt=sp.Poly(sp.expand((F0+a*Q+a*a*R).subs(dict(zip(X,X+a*v0)),simultaneous=True)),a)
  assert sp.expand(rebuilt.nth(1)-qn)==0 and sp.expand(rebuilt.nth(2)-rn)==0
  assert normalize_translation(F0,qn,rn)[2]==sp.zeros(3,1)
  RR=quotient_relations(F0,g);assert RR.rank()==3
  matrix=degree_four_matrix(RR);assert matrix.shape==(81,81) and matrix.rank()==rank
  cases.append({'k':k,'gamma':g,'gradient_pivot_rows':piv,'degree_four_rank':rank,'admissible':rank==66})
 # A nontrivial projective representative and the exact recovered generator matrix.
 F0=x**3+y**3+z**3+3*x*y*z;Q0=2*x*y+3*x*z+5*y*z;R0=7*x+11*y+13*z
 Q0,R0,_,_=normalize_translation(F0,Q0,R0)
 M=sp.Matrix([[1,2,0],[0,1,3],[0,0,1]]);kap=sp.Rational(2,3)
 sub=dict(zip(X,M*X));Ft=sp.expand(kap*F0.subs(sub,simultaneous=True));Qt=sp.expand(kap*Q0.subs(sub,simultaneous=True));Rt=sp.expand(kap*R0.subs(sub,simultaneous=True))
 qb,rb,v0,_=normalize_translation(Ft,Qt,Rt)
 transform=sp.Poly(sp.expand(kap*(F0+a*Q0+a*a*R0).subs({a:t*a,**dict(zip(X,M*(X+t*a*v0)))},simultaneous=True)),a)
 assert sp.expand(transform.nth(0)-Ft)==0
 assert sp.expand(transform.nth(1)-t*qb)==0 and sp.expand(transform.nth(2)-t*t*rb)==0
 frames=[exact_flex_frames(0,1),exact_flex_frames(3,0)]
 report={'status':'PASS','scope':'Smooth leading cubic only; proof_written, independent audit pending.',
         'universal_Taylor_identity':True,'unique_gradient_translation':True,
         'residual_weights':[1,1,1,2,2,2],'full_generator_lift_checked':True,
         'finite_comparison_bound':6048,'rank_examples':cases,'exact_flex_examples':frames,
         'source':'Artebani--Dolgachev arXiv:math/0611590v3, Section2; algebraically closed characteristic0.'}
 (root/'certificates/cy_alpha_smooth_cubic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha smooth cubic; universal translation/weights, full flex comparisons, exact AS ranks',flush=True)
if __name__=='__main__':main()
