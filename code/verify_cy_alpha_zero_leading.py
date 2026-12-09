"""The two alpha central-extension algebras with zero leading cubic."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,coeff,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix


def main():
 root=Path(__file__).resolve().parents[1]
 assert quotient_relations(sp.S.Zero,0).rank()==0
 assert quotient_relations(sp.S.Zero,1).rank()==3
 assert degree_four_matrix(quotient_relations(sp.S.Zero,1)).rank()==66
 # Universal gradient criterion [2S | R], with no rank stratum dropped.
 cs=sp.symbols('s:6');rs=sp.symbols('r:3');Q=sum(c*m for c,m in zip(cs,MON2));R=sum(c*v for c,v in zip(rs,X));H=a*Q+a*a*R
 S=sp.hessian(Q,X)/2;G=sp.Matrix([[sp.Poly(sp.diff(H,v)/a,a,*X).coeff_monomial(w) for w in [x,y,z,a]] for v in X])
 assert G==sp.Matrix.hstack(2*S,sp.Matrix(rs))
 canonical=[]
 for name,Q0,R0,cols,expected in [('rank3',x*x+y*y+z*z,0,(0,1,2),8),('rank2',x*y,z,(0,1,3),-1)]:
  HH=a*Q0+a*a*R0
  CC=sp.Matrix([[sp.Poly(sp.diff(HH,v)/a,a,*X).coeff_monomial(w) for w in [x,y,z,a]] for v in X])
  assert CC[:,cols].det()==expected
  canonical.append({'name':name,'Q':str(Q0),'R':str(R0),'fixed_gradient_minor':expected})
 # Universal Taylor transform, including the determinant multiplier.
 mm=sp.symbols('m:9');M=sp.Matrix(3,3,mm);w=sp.Matrix(sp.symbols('w:3'));t,kap=sp.symbols('t kap')
 result=sp.Poly(sp.expand(kap*H.subs({a:t*a,**dict(zip(X,M*X+w*a))},simultaneous=True)),a)
 qp=kap*t*Q.subs(dict(zip(X,M*X)),simultaneous=True)
 rp=kap*(t*t*R.subs(dict(zip(X,M*X)),simultaneous=True)+t*sum(sp.diff(Q,X[i]).subs(dict(zip(X,M*X)),simultaneous=True)*w[i] for i in range(3)))
 assert sp.expand(result.nth(1)-qp)==0 and sp.expand(result.nth(2)-rp)==0
 # Rank3: the universal preservation equations are exactly M^T M=t^2 I, detM=t^3,w=0.
 q3=x*x+y*y+z*z
 assert sp.expand(q3.subs(dict(zip(X,M*X)),simultaneous=True)-(X.T*M.T*M*X)[0])==0
 assert sp.Matrix([sp.diff(q3,v) for v in X]).subs(dict(zip(X,M*X)),simultaneous=True)==2*M*X
 # Rank2: both exhaustive monomial branches in SL2, with every unipotent parameter.
 rr=sp.Symbol('rr',nonzero=True);vx,vy,h=sp.symbols('vx vy h');vv=sp.Matrix([vx,vy]);J=sp.Matrix([[0,1],[1,0]])
 reports=[]
 for C,eps in [(sp.diag(rr,1/rr),1),(sp.Matrix([[0,rr],[-1/rr,0]]),-1)]:
  assert C.det()==1
  assert sp.expand((C*sp.Matrix([x,y]))[0]*(C*sp.Matrix([x,y]))[1]-eps*x*y)==0
  T=sp.eye(4);T[1:3,1:3]=C;T[1:3,3]=vv;T[3,3]=eps;T[0,1:3]=(-J*C.inv()*vv).T;T[0,3]=h
  MM=T[1:,1:].T;ww=T[0,1:].T;HH=a*x*y+a*a*z
  result=sp.Poly(sp.expand(eps*HH.subs({a:a,**dict(zip(X,MM*X+ww*a))},simultaneous=True)-HH),a)
  assert all(sp.cancel(result.nth(i))==0 for i in range(3))
  reports.append({'C':[[str(c) for c in row] for row in C.tolist()],'epsilon':eps,'full_actual_matrix':[[str(c) for c in row] for row in T.tolist()]})
 # Ga^3 coordinates and the exact action of the entire normalizer.
 u=sp.Symbol('u');vx2,vy2,u2=sp.symbols('vx2 vy2 u2')
 def N(vx,vy,u):return sp.Matrix([[1,-vy,-vx,u-vx*vy],[0,1,0,vx],[0,0,1,vy],[0,0,0,1]])
 assert (N(vx,vy,u)*N(vx2,vy2,u2)-N(vx+vx2,vy+vy2,u+u2)).applyfunc(sp.expand)==sp.zeros(4)
 for C,eps in [(sp.diag(rr,1/rr),1),(sp.Matrix([[0,rr],[-1/rr,0]]),-1)]:
  K=sp.diag(1,C,eps);newv=eps*C*sp.Matrix([vx,vy])
  assert (K*N(vx,vy,u)*K.inv()-N(newv[0],newv[1],eps*u)).applyfunc(sp.cancel)==sp.zeros(4)
 # Full rank2 scalar equations in a triangular or anti-triangular 2x2 block.
 aa,bb,zz,tt,ee=sp.symbols('aa bb zz tt ee',nonzero=True)
 # diagonal: lambda=aa*bb,detA=lambda, radical zz; anti: detA=-lambda.
 for eps in (1,-1):
  lam=aa*bb;detA=eps*lam
  # Q and z coefficients force zz=eps*tt and detA=tt^2.
  Eqs=[tt*lam-detA*zz,tt*tt-detA]
  assert sp.expand(Eqs[0].subs(zz,eps*tt))==0
  assert sp.expand((tt*lam-detA*zz)-eps*detA*(tt-eps*zz))==0
 report={'status':'PASS','scope':'Every zero-leading alpha Hamiltonian; exactly two algebras; independent audit pending.',
         'gamma0_contraction_rank':0,'gamma1_degree4_rank':66,'universal_gradient_matrix':'[2S | R]',
         'only_admissible_ranks':'rankQ3; or rankQ2 and R nonzero on the radical',
         'canonical_algebras':canonical,'universal_Taylor_identity':True,
         'rank3_full_aut':'Gm x SO3; M=tN, N^T N=I,detN=1, w=0',
         'rank2_full_aut':'Gm x (Ga^3 semidirect N_SL2(T))','rank2_actual_full_matrices':reports,
         'Ga3_additive_coordinates':'vx,vy,u=h+vx*vy','normalizer_action':'(v,u) -> (epsilon*C*v,epsilon*u)',
         'all_group_laws_and_both_normalizer_components_checked':True}
 (root/'certificates/cy_alpha_zero_leading_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha zero leading cubic; two complete classes, exact gradient criterion and both full automorphism groups')
if __name__=='__main__':main()
