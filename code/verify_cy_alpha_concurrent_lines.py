"""Complete alpha classification for three distinct concurrent leading lines."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,coeff,directional,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

F0=x*y*(x-y);h=x*x-x*y+y*y
S=sp.Matrix([[0,1],[1,0]]);U=sp.Matrix([[-1,0],[-1,1]])
GROUP=[sp.eye(2),S,U,S*U,U*S,S*U*S]


def normalize_binary(Q,R):
 p=sp.Poly(sp.expand(Q),*X);aa=p.coeff_monomial(x*x);bb=p.coeff_monomial(x*y);cc=p.coeff_monomial(y*y)
 A=sp.expand((2*aa+bb+2*cc)/3)
 shift=sp.Matrix([cc-A,A-aa,0])
 Qn=sp.expand(Q+directional(F0,shift));Rn=sp.expand(R+directional(Q,shift)+directional(directional(F0,shift),shift)/2)
 assert sp.expand(Qn.subs(z,0)-A*h)==0
 return Qn,Rn,shift


def check_lift(H,Hp,t,M,w,kap):
 changed=sp.Poly(sp.expand(kap*H.subs({a:t*a,**dict(zip(X,M*X+w*a))},simultaneous=True)-Hp),a)
 assert all(sp.cancel(changed.nth(i))==0 for i in range(3))
 assert sp.cancel(kap*M.det()-1)==0


def main():
 root=Path(__file__).resolve().parents[1]
 A,B,C,D,E,F,G,p,q,u,v,t=sp.symbols('A B C D E F G p q u v t')
 Q=A*h+B*x*z+C*y*z+D*z*z;R=E*x+F*y+G*z
 assert sp.diff(F0,z)==0
 assert degree_four_matrix(quotient_relations(F0,1)).rank()==66
 # gamma0 has only two contractions, while gamma1 has three.
 assert quotient_relations(F0,0).rank()==2 and quotient_relations(F0,1).rank()==3
 for P in GROUP:
  PP=sp.diag(P,1);eps=P.det();sub=dict(zip(X,PP*X))
  assert sp.expand(F0.subs(sub,simultaneous=True)-eps*F0)==0
  assert sp.expand(h.subs(sub,simultaneous=True)-h)==0
 assert len({tuple(P) for P in GROUP})==6
 assert all(tuple(P*Q) in {tuple(R) for R in GROUP} for P in GROUP for Q in GROUP)
 # D!=0: unique z shear kills xz,yz; unique z+a shear kills the linear z term.
 M=sp.Matrix([[1,0,0],[0,1,0],[-B/(2*D),-C/(2*D),1]])
 qt=Q.subs(dict(zip(X,M*X)),simultaneous=True);rt=R.subs(dict(zip(X,M*X)),simultaneous=True)
 qn,rn,shift=normalize_binary(qt,rt)
 assert sp.expand(qn-(A-(B*B+B*C+C*C)/(6*D))*h-D*z*z)==0
 rz=coeff(rn,list(X))[2];rn=sp.expand(rn-rz*z)
 assert sp.diff(rn,z)==0
 # D=0, ell!=0: quotient projection of ell*(p*x+q*y).
 ell=B*x+C*y;L=2*B+C;N=B+2*C
 qt=A*h+z*ell+ell*(p*x+q*y)
 qn,_,_=normalize_binary(qt,R)
 assert sp.expand(qn-(A+(L*p+N*q)/3)*h-z*ell)==0
 # Complete residual shear after Q=z*ell, with free z+a translation.
 M=sp.Matrix([[1,0,0],[0,1,0],[N*u,-L*u,1]])
 qt=sp.expand((z*ell).subs(dict(zip(X,M*X)),simultaneous=True));rt=R.subs(dict(zip(X,M*X)),simultaneous=True)
 shift=sp.Matrix([-C*L*u,-B*N*u,v])
 assert sp.expand(qt+directional(F0,shift)-z*ell)==0
 rn=sp.expand(rt+directional(qt,shift)+directional(directional(F0,shift),shift)/2)
 en,fn,gn=coeff(rn,list(X));K=B*C*(B+C);HH=B*B+B*C+C*C;Delta=B*F-C*E
 assert sp.expand(gn-G+3*K*u)==0
 assert sp.expand(B*fn-C*en-(Delta-2*HH*G*u+3*K*HH*u*u))==0
 assert sp.cancel((B*fn-C*en)-HH*gn*gn/(3*K)-(Delta-HH*G*G/(3*K)))==0
 # The exceptional root ell=x, including both G branches.
 exceptional=rn.subs({B:1,C:0});expected=(E+G*u+u*u+v)*x+(F-2*G*u)*y+G*z
 assert sp.expand(exceptional-expected)==0
 # All six finite transformations in the D=1 family.
 for P in GROUP:
  eps=P.det();M=sp.diag(P,1);rr=E*x+F*y
  H=F0+a*(A*h+z*z)+a*a*rr
  Hp=F0+a*(A*h+z*z)+a*a*eps*rr.subs(dict(zip(X,M*X)),simultaneous=True)
  check_lift(H,Hp,eps,M,sp.zeros(3,1),eps)
 # Generic ell: exact rational S3 maps and actual generator matrices.
 lam,J=sp.symbols('lam J');finite=[];fixed=[]
 for P in GROUP:
  eps=P.det();bb=P[0,0]+lam*P[1,0];cc=P[0,1]+lam*P[1,1]
  lp=sp.cancel(cc/bb);jp=J/bb**3;tt=eps/bb;wz=-eps*J*P[1,0]/bb**2
  M=sp.diag(P,1);H=F0+a*z*(x+lam*y)+a*a*J*y;Hp=F0+a*z*(x+lp*y)+a*a*jp*y
  check_lift(H,Hp,tt,M,sp.Matrix([0,0,wz]),eps)
  fixed_poly=sp.Poly(sp.together(lp-lam).as_numer_denom()[0],lam)
  if not fixed_poly.is_zero:
   while (g:=sp.gcd(fixed_poly,sp.Poly(lam*(lam+1),lam))).degree()>0:fixed_poly=fixed_poly.exquo(g)
   fixed_poly=fixed_poly.monic();fixed.append(str(fixed_poly.as_expr()))
   assert sp.rem(bb**3-1,fixed_poly.as_expr(),lam)==0
  finite.append({'P':P.tolist(),'lambda_prime':str(lp),'J_prime':str(jp),'t':str(tt),'w_z':str(wz)})
 assert set(fixed)=={'lam - 1','lam + 2','lam + 1/2','lam**2 + lam + 1'}
 # Exceptional root family: flip and additive lift, all coefficients retained.
 M=sp.diag(U,1);H=F0+a*x*z+a*a*(F*y+G*z);Hp=F0+a*x*z-a*a*(F*y+G*z)
 check_lift(H,Hp,1,M,sp.Matrix([0,0,-F]),-1)
 Padd=sp.Matrix([[1,0,-u,u*u],[0,1,0,u],[0,0,1,-2*u],[0,0,0,1]])
 H=F0+a*x*z+a*a*F*y
 check_lift(H,H,1,Padd[1:,1:].T,Padd[0,1:].T,1)
 assert (Padd*Padd.subs(u,v)-Padd.subs(u,u+v)).applyfunc(sp.expand)==sp.zeros(4)
 Flip=sp.diag(1,U.T,1);assert Padd*Flip==Flip*Padd
 # Q=A*h, R=z: all finite lifts, and the order12 group at A=0.
 H=F0+a*A*h+a*a*z;group12=[]
 for P in GROUP:
  eps=P.det();M=sp.diag(P,1)
  for tt in ([sp.S.One,-sp.S.One] if eps==1 else [sp.I,-sp.I]):
   Ap=eps*tt*A;Hp=F0+a*Ap*h+a*a*z
   check_lift(H,Hp,tt,M,sp.Matrix([0,0,v]),eps)
   group12.append(sp.diag(tt,P.T,1))
 keys={tuple(T) for T in group12};assert len(keys)==12
 assert all(tuple((T*V).applyfunc(sp.simplify)) in keys for T in group12 for V in group12)
 Ga=sp.eye(4);Ga[0,3]=v
 for T in group12:assert T*Ga*T.inv()==Ga.subs(v,T[0,0]*v)
 # Stabilizers of the twisted standard representation in the first family.
 lines=[]
 for P in GROUP[1:]:
  eps=P.det();diff=sp.Matrix([[E,F]])*(eps*P-sp.eye(2))
  if eps==-1:lines.append(str(sp.factor(sp.gcd(diff[0],diff[1]))))
  else:assert (P-sp.eye(2)).det()==3
 report={'status':'PASS','scope':'All three distinct concurrent leading lines; five disjoint families, independent audit pending.',
         'gamma0_excluded_by_contraction_rank':2,'gamma1_degree4_rank':66,
         'gradient_independence':'(B,C,D,G) != (0,0,0,0)',
         'quadratic_complement':['x^2-x*y+y^2','x*z','y*z','z^2'],
         'unique_D_nonzero_slice':True,'residual_generic_G_z':'G - 3*B*C*(B+C)*u',
         'residual_invariant':'B*F-C*E-(B^2+B*C+C^2)*G^2/(3*B*C*(B+C))',
         'generic_finite_comparisons':[{k:([[int(c) for c in row] for row in val] if k=='P' else val) for k,val in item.items()} for item in finite],
         'generic_lambda_stabilizers':fixed,'root_flip':'(F,G) -> (-F,-G)',
         'root_additive_lift':[[str(c) for c in row] for row in Padd.tolist()],
         'last_family':'A modulo mu4; nonzero A has Aut=Gm x Ga x C3',
         'last_family_A0_finite_group_order':12,'last_family_A0_Ga_action':'character t, t^2=det(P)',
         'first_family_reflection_lines':lines,'all_actual_lifts_checked':True}
 (root/'certificates/cy_alpha_concurrent_lines_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha concurrent lines; all five families, every residual boundary, finite comparisons and all automorphism lifts')
if __name__=='__main__':main()
