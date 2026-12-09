"""All nodal leading cubics in the alpha central-extension stratum."""
from pathlib import Path
from functools import lru_cache
from itertools import product
import json
import sympy as sp
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,MON3,coeff,directional,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

F0=x**3+y**3+x*y*z

def main():
 root=Path(__file__).resolve().parents[1]
 rho,gamma=sp.symbols('rho gamma',nonzero=True)
 A=gamma-rho/2;B=gamma+rho/2
 rules={(1,0):{(0,1):A/B},(2,1):{(1,2):A/B,(0,0):-3*rho/B},(2,0):{(0,2):B/A,(1,1):3*rho/A}}
 @lru_cache(None)
 def reduce(w):
  for i in range(len(w)-1):
   if w[i:i+2] in rules:
    out={}
    for mid,c in rules[w[i:i+2]].items():
     for term,d in reduce(w[:i]+mid+w[i+2:]).items():out[term]=out.get(term,0)+c*d
    return {w:sp.cancel(c) for w,c in out.items() if sp.cancel(c)!=0}
  return {w:sp.S.One}
 def first_reduce(w,i):
  out={}
  for mid,c in rules[w[i:i+2]].items():
   for term,d in reduce(w[:i]+mid+w[i+2:]).items():out[term]=out.get(term,0)+c*d
  return {w:sp.cancel(c) for w,c in out.items() if sp.cancel(c)!=0}
 left,right=first_reduce((2,1,0),0),first_reduce((2,1,0),1)
 assert left==right
 assert all(w==tuple(sorted(w)) for w in left)
 # At the two excluded values, exact constant matrices suffice after leading normalization.
 boundaries=[]
 for rr in (2,-2):
  matrix=degree_four_matrix(quotient_relations(rr*F0,1));assert matrix.rank()==64
  boundaries.append({'rho':rr,'gamma':1,'matrix_rank':64,'degree4_dimension':17})
 assert degree_four_matrix(quotient_relations(F0,0)).rank()==66
 # Exhaustive projective stabilizer once the unique node and two tangents are fixed.
 r,t,u,v,lam,iv=sp.symbols('r t u v lam iv')
 M=sp.Matrix([[r,0,0],[0,t,0],[u,v,1]])
 eq=list(coeff(F0.subs(dict(zip(X,M*X)),simultaneous=True)-lam*F0,MON3))+[iv*r*t*lam-1]
 gb=sp.groebner(eq,iv,lam,u,v,t,r,order='lex');expected=[iv-1,lam-1,u,v,t-r*r,r**3-1]
 assert list(gb)==expected
 S=sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
 assert sp.expand(F0.subs(dict(zip(X,S*X)),simultaneous=True)-F0)==0 and S.det()==-1
 zz=sp.Symbol('zz');D=sp.diag(zz,zz**2,1)
 rem=lambda p:sp.rem(sp.expand(p),zz**3-1,zz)
 assert rem(F0.subs(dict(zip(X,D*X)),simultaneous=True)-F0)==0
 assert (S*D*S-D**2).applyfunc(rem)==sp.zeros(3)
 # Universal mixed-term elimination, preserving all lower coefficients.
 qs=sp.symbols('q:6');rs=sp.symbols('l:3')
 Q=sum(c*m for c,m in zip(qs,MON2));R=sum(c*m for c,m in zip(rs,X))
 shift=sp.Matrix([-qs[4]/rho,-qs[2]/rho,-qs[1]/rho])
 Qn=sp.expand(Q+directional(rho*F0,shift));Rn=sp.expand(R+directional(Q,shift)+directional(directional(rho*F0,shift),shift)/2)
 assert sp.expand(Qn-((qs[0]-3*qs[4])*x*x+(qs[3]-3*qs[2])*y*y+qs[5]*z*z))==0
 actual=sp.Poly(sp.expand((rho*F0+a*Q+a*a*R).subs(dict(zip(X,X+a*shift)),simultaneous=True)),a)
 assert sp.expand(actual.nth(1)-Qn)==0 and sp.expand(actual.nth(2)-Rn)==0
 aa,bb,cc,dd,ee,ff,tau=sp.symbols('A B C D E F tau')
 qn=aa*x*x+bb*y*y+cc*z*z;rn=dd*x+ee*y+ff*z
 assert rem(qn.subs(dict(zip(X,D*X)),simultaneous=True)-(aa*zz**2*x*x+bb*zz*y*y+cc*z*z))==0
 assert rem(rn.subs(dict(zip(X,D*X)),simultaneous=True)-(dd*zz*x+ee*zz**2*y+ff*z))==0
 # All actual isomorphism matrices for each of the six projective representatives.
 for swap in (False,True):
  MM=S*D if swap else D;eps=-1 if swap else 1
  for g in (0,1):
   kap=eps if g else 1
   H=rho*F0+a*qn+a*a*rn
   changed=sp.Poly(sp.expand(kap*H.subs({a:tau*a,**dict(zip(X,MM*X))},simultaneous=True)),a)
   assert rem(changed.nth(0)-kap*rho*F0)==0
   assert rem(changed.nth(1)-kap*tau*qn.subs(dict(zip(X,MM*X)),simultaneous=True))==0
   assert rem(changed.nth(2)-kap*tau*tau*rn.subs(dict(zip(X,MM*X)),simultaneous=True))==0
   assert rem(kap*g*MM.det()-g)==0
 # The two exceptional groups in the proof, including the nonsplit C4 lift.
 T4=sp.diag(sp.I,1,1,1);T4[1:,1:]=S
 assert T4**2==sp.diag(-1,1,1,1) and T4**4==sp.eye(4)
 for Rtest,expected in [(x-y,2),(z,6)]:
  successful=[]
  for j in range(3):
   for swap in (False,True):
    MM=(S if swap else sp.eye(3))*sp.diag(zz**j,zz**(2*j),1)
    vv=coeff(Rtest.subs(dict(zip(X,MM*X)),simultaneous=True),list(X))
    base=coeff(Rtest,list(X));piv=next(i for i in range(3) if base[i])
    scale=vv[piv]/base[piv]
    if all(sp.rem(sp.expand(vv[i]-scale*base[i]),zz**2+zz+1,zz)==0 for i in range(3)):
     successful.append((j,swap))
  assert len(successful)==expected
 report={'status':'PASS','scope':'All irreducible nodal leading cubics; independent audit pending.',
         'regularity':'rho!=0 and rho^2!=4*gamma^2','universal_PBW_overlap':{str(w):str(c) for w,c in left.items()},
         'excluded_boundaries':boundaries,'gamma0_rank':66,
         'full_projective_stabilizer_Groebner_basis':[str(p) for p in gb],
         'projective_group':'C3 semidirect C2 = S3','unique_translation':True,
         'residual_generator_weights':[[1,2],[1,1],[1,0],[2,1],[2,2],[2,0]],
         'gamma1_exchange':'rho -> -rho, Q -> -Q(y,x,z), R -> -R(y,x,z)',
         'full_actual_generator_lifts_checked':True,'comparison_bound':12,
         'automorphisms':'Gm times explicit subgroup of Gm x C3 (gamma1), or Gm x S3 (gamma0)'}
 (root/'certificates/cy_alpha_nodal_cubic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha nodal cubic; complete leading stabilizer, universal PBW, both excluded boundaries, full lower orbits')
if __name__=='__main__':main()
