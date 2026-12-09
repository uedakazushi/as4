"""Entire original Szero geometric candidate normal form on the coefficient open."""
from pathlib import Path
import json,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources

def verify_Szero_open_normal_form(root,literal):
 st=time.monotonic();old,Q,Phi,P=fresh_Szero_sources(root);A,H,C,D,f,j,p,w,x,y=old.gens();zero=old.constant(0);one=old.constant(1)
 # C=0 branch, using H=0 supplied by the pinned previous theorem.
 im=[A,zero,zero,D,f,j,p,w,x,y];q0=[q.compose(*im)for q in Q];p0=P.compose(*im);T=A+2*D
 assert q0[0]==-T*f/2 and q0[5]==T*j
 assert q0[1].compose(A,H,C,D,zero,zero,p,w,x,y)==-(x*y-1)*p*p/2
 imD0=[zero,zero,zero,zero,f,j,p,w,x,y]
 assert Q[2].compose(*imD0)==-2*w*f and Q[4].compose(*imD0)==w*j
 assert divmod(P.compose(*imD0),w)[1]==zero
 # Remaining C=0,T=0,D!=0 chart: normalize D=1 and replay a full QQ unit witness.
 cc=fmpq_mpoly_ctx.get(tuple(literal['variables']));z,ff,jj,pp,ww,xx,yy=cc.gens();zz=cc.constant(0);oo=cc.constant(1);images=[-2*oo,zz,zz,oo,ff,jj,pp,ww,xx,yy]
 sources=[q.compose(*images)for q in Q+Phi];sources=[q for q in sources if q];sources.append(z*P.compose(*images)-1)
 assert sources==[fmpq_mpoly(q,cc)for q in literal['source_polynomials']]
 weights=[(r['source'],fmpq_mpoly(r['coefficient'],cc))for r in literal['identity']]
 assert sum((sources[k]*q for k,q in weights),zz)==oo
 # Normalize C=-1. The j=0 branch gives p=0,T=y=w=0 and Q12=-2.
 im=[A,zero,-one,D,f,j,p,w,x,y];qc=[q.compose(*im)for q in Q]
 assert qc[5]==T*j-2*p
 assert qc[0].compose(A,H,C,D,f,zero,zero,w,x,y)==-(T/2-2*y)*f
 assert qc[1].compose(A,H,C,D,f,zero,zero,w,x,y)==-2*T
 assert qc[2].compose(A,H,C,D,f,zero,zero,w,x,y)==((3*A+2*D)*y-2*w)*f
 assert Q[12].compose(-2*D,zero,-one,D,f,zero,zero,zero,x,zero)==-2
 # Odd equations divided by the now nonzero j. No parameter denominator is used here.
 rc=fmpq_mpoly_ctx.get(('k','A','D','x','y'));k,aa,dd,xx,yy=rc.gens();z=rc.constant(0);o=rc.constant(1);TT=aa+2*dd
 im=[aa,z,-o,dd,k,o,TT/2,TT*yy/2+aa*TT/4,xx,yy];q14=Q[14].compose(*im);R0=(4*yy-TT)*k+4-xx*TT
 assert Q[0].compose(*im)==R0/2
 def linear(q):
  a={};b={}
  for m,c in q.to_dict().items():
   assert m[0]<=1;mm=(0,)+m[1:];(a if m[0]else b)[mm]=c
  return rc.from_dict(a),rc.from_dict(b)
 ar,br=linear(R0);aq,bq=linear(q14);res=ar*bq-aq*br
 assert 20*res==(xx*yy-1)*(TT**3-4*yy*TT*TT+16*xx*TT-64)
 # h=T/4 is a nonzero marked cubic root. xy!=1 makes y-h and h^2*y+1 units.
 mc=fmpq_mpoly_ctx.get(('f','E','I','h','y'));F,E,I,h,Y=mc.gens();z=mc.constant(0);o=mc.constant(1);unit=h*I-1
 def red(q):return divmod(q,unit)[1]
 X=I+Y*h-h*h;B0=-2*h**3+h*h*Y-1;L=(Y-h)*B0;rhs=-4*h**4;rel=L*F*F-rhs
 assert red(X*Y-1-(Y-h)*(h*h*Y+1)*I)==z
 assert red((4*Y-4*h)*F+4-4*h*X-4*(Y-h)*(F-h*h))==z
 im=[2*h-2*E,z,-o,h+E,F,F*I*I,2*F*I,2*h*(h+Y-E),X,Y]
 qm=[red(q.compose(*im))for q in Q];ph=[red(q.compose(*im))for q in Phi]
 assert all(not qm[n]for n in [0,2,4,5,6,14])
 assert red(h**3*qm[1]+2*rel)==z
 assert red(qm[3]-h*h*qm[1]+8*h*E*(E-2*h))==z
 def numerator(poly,branch):
  poly=poly.compose(F,branch*h,I,h,Y);ans=z;quot=z
  for m,c in poly.to_dict().items():
   n=m[0]//2;assert n<=2;mm=(m[0]%2,)+m[1:];base=mc.from_dict({mm:c})
   ans+=base*rhs**n*L**(2-n)
   quot+=base*L**(2-n)*sum(((L*F*F)**(n-1-b)*rhs**b for b in range(n)),z)
  ans=red(ans);assert red(L*L*poly-ans-rel*quot)==z
  return ans
 assert numerator(ph[0],2)==red(-16*h*(Y-h)*B0**3)
 a=-4*h**3+3*h*h*Y-1
 assert numerator(ph[6],0)==red(32*h*(h*h*Y+1)*a*B0)
 # Converse: every displayed parameter model satisfies ALL original Q and Phi.
 pc=fmpq_mpoly_ctx.get(('r','I','J','h'));r,I,J,h=pc.gens();u=h**3;z=pc.constant(0);o=pc.constant(1)
 X=(u+4)*I/3;Y=(4*u+1)*I*I/3;F=3*r*u*J
 im=[2*h,z,-o,h,F,F*I*I,2*F*I,2*h*(h+Y),X,Y]
 def clear(poly):
  if not poly:return poly
  ki=max(m[1]for m in poly.monoms());kj=max(m[2]for m in poly.monoms());ans=z
  for m,c in poly.to_dict().items():ans+=c*r**m[0]*h**(m[3]+ki-m[1])*(u+1)**(kj-m[2])
  return divmod(ans,r*r-2)[1]
 assert all(not clear(q.compose(*im))for q in Q+Phi)
 PP=P.compose(*im);assert not clear(PP+96*u*(u-1)*J)
 K=16*X**3+16*Y**3-3*X*X*Y*Y-90*X*Y+125;assert not clear(K)
 assert not clear(X*Y-1-4*(u+1)**2*I**3/9)
 assert not clear(X**3-Y**3-(u*u-1)*(u*u-52*u+1)*I**6/27)
 assert not clear(F*F-18*u*u*J*J)
 return {'status':'PASS_ORIGINAL_TZERO_SZERO_ALL_GEOMETRIC_CANDIDATES_EXPLICIT_NORMAL_FORM_OFF_XY1_AND_DIAGONALS',
 'Czero_normalized_original_QQ_unit_sources':len(sources),'Czero_unit_nonzero_coefficients':len(weights),'Czero_unit_coefficient_monomials':sum(len(q)for k,q in weights),
 'fresh_Cunit_jzero_original_Q12_nonzero_constant':-2,
 'marked_root_cubic_from_exact_linear_resultant':True,'E_two_geometric_branches_and_wrong_branch_excluded':True,
 'normal_form_parameters':'h!=0, r^2=2, u=h^3; u!=+-1 and u^2-52u+1!=0',
 'x':'(u+4)/(3*h)','y':'(4*u+1)/(3*h^2)','f':'3*r*u/(u+1)',
 'normalized_coordinates':'S=H=0,C=-1,A=2h,D=h,j=f/h^2,p=2f/h,w=2h(h+y)',
 'P':'-96*u*(u-1)/(u+1)','necessary_coefficient_curve':'16(x^3+y^3)-3x^2*y^2-90xy+125=0',
 'both_r_signs_and_all30_original_Q_Phi_verified_after_only_h_uplus1_denominators':True,
 'all_geometric_candidates_exhausted_on_stated_coefficient_open':True,
 'AS_sufficiency_full_isomorphism_moduli_scheme_or_global_AS4_complete':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
