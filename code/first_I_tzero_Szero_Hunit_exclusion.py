"""Original full-plane v4=0,H!=0 exclusion away from xy=1 and x^3=y^3."""
from pathlib import Path
import json,functools,itertools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly

def fresh_Szero_sources(root):
 root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qc=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
 ctx=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));A,H,C,D,f,j,p,w,x,y=ctx.gens();zero=ctx.constant(0);pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def param(text):return sum((co*x**int(a)*y**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),zero)
 V=[zero]*12;V[1]=A;V[3]=2*C-2*H;V[5]=f;V[6]=C;V[8]=D;V[9]=j;V[11]=w;V[7]=x*f+y*j-(x*y+1)*p/4;V[0]=(x*y+3)*p/2-2*x*f-2*y*j
 rows=[[param(q)for q in row]for row in family['linear_rows']];assert rows[1][2]==fmpq(2,3)and rows[2][10]==1
 V[2]=-sum((co*V[k]for k,co in enumerate(rows[1])if k!=2),zero)*fmpq(3,2);V[10]=-sum((co*V[k]for k,co in enumerate(rows[2])if k!=10),zero)
 assert all(sum((co*v for co,v in zip(row,V)),zero)==zero for row in rows)
 vc=fmpq_mpoly_ctx.get(tuple('v'+str(k)for k in range(12))+('x','y','t'));texts=qc['known_six_quadrics']+[r['quadric']for r in qc['records']]+[qc['reflected_quadric']]
 Q=[fmpq_mpoly(q.replace('**','^'),vc).compose(*V,x,y,zero)for q in texts];M=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  M[a][b]=sum((param(q)*v for q,v in zip(row,V)),zero);M[b][a]=-M[a][b]
 @functools.cache
 def pf(ix):
  if not ix:return ctx.constant(1)
  return sum(((-1)**(k+1)*M[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),zero)
 P=pf(tuple(range(6)));Phi=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)]
 return ctx,Q,Phi,P

def verify_Szero_Hunit_open_exclusion(root):
 st=time.monotonic();ctx,Q,Phi,P=fresh_Szero_sources(root);A,H,C,D,f,j,p,w,x,y=ctx.gens();zero=ctx.constant(0)
 assert Q[10]==-8*A*H and 3*Q[3]-2*Q[12]+fmpq(3,2)*Q[13]==4*H*(H+C)
 image=[zero,ctx.constant(1),ctx.constant(-1),D,f,j,p,w,x,y];qq=[q.compose(*image)for q in Q]
 assert qq[0]==(y-D)*f-2*j and qq[4]==-2*f+(w-D*y)*j
 assert qq[2].compose(A,H,C,D,zero,zero,p,w,x,y)==(x*y-1)*p
 sub=[A,H,C,D,f,(y-D)*f/2,p,w,x,y]
 assert (qq[2]-qq[5]).compose(*sub)==f*(4*x-y*y+D*D-2*(w-D*y))
 # f=0 would force j=p=0 on xy!=1 and contradict the pinned full fixed-Szero exclusion.
 # Otherwise h=(y-D)/2 and t=y-h are units, with the following exact coordinates.
 cc=fmpq_mpoly_ctx.get(('f','I','J','h','t'));F,I,J,h,t=cc.gens();zz=cc.constant(0);one=cc.constant(1);units=[h*I-1,t*J-1]
 def red(q):
  for unit in units:q=divmod(q,unit)[1]
  return q
 X=I+h*t;Y=h+t;DD=t-h;W=t*t-h*h+2*I;a=I+h*h+h*t
 assert red(X*Y-1-t*a)==zz and X+h*h==a
 assert red(X-h*Y-(1-h**3)*I)==zz
 im=[zz,one,-one,DD,F,h*F,4*F*J,W,X,Y]
 modelQ=[red(q.compose(*im))for q in Q];ph=[red(q.compose(*im))for q in Phi];pp=red(P.compose(*im))
 assert all(not modelQ[k]for k in [0,2,4,5,6,14])
 r=h*t*t;den=4-r;rel=den*F*F-r
 assert red(3*h*h*t*t*modelQ[7]-4*(h**3-1)*rel)==zz
 # h^3-1 is nonzero away from x^3=y^3; r is a unit, so den is also a unit.
 def cleared(poly,power):
  ans=zz;quotient=zz
  for m,co in poly.to_dict().items():
   k=m[0]//2;e=m[0]%2;assert k<=power
   mm=(e,)+m[1:];base=cc.from_dict({mm:co});ans+=base*r**k*den**(power-k)
   quotient+=base*den**(power-k)*sum(((den*F*F)**(k-1-b)*r**b for b in range(k)),zz)
  ans=red(ans);assert red(den**power*poly-ans-rel*quotient)==zz
  return ans
 num12=cleared(ph[12],2);num0=cleared(ph[0],2)
 assert num12==red(4*h*t**4*(2*h+t)*den)
 assert cleared(pp,1)==red(4*t**3*den)
 # Phi12 forces t=-2h; evaluate Phi0's numerator with only h inverted.
 last=fmpq_mpoly_ctx.get(('f','I','h'));ff,ii,hh=last.gens();unit=hh*ii-1
 tail=num0.compose(ff,ii,-ii/2,hh,-2*hh);tail=divmod(tail,unit)[1]
 assert tail==512*hh**3*(hh**3-1)**2
 return {'status':'PASS_ORIGINAL_TZERO_SZERO_HUNIT_EMPTY_OFF_XY1_AND_CUBIC_DIAGONALS',
 'fresh_full_Szero_original_3L_kernel_Q15_Phi15_and_P':True,'all_closed_open_conditions':['xy!=1','x^3!=y^3'],
 'H=(2v6-v3)/2_on_v4_zero':True,'H_unit_forces_A0_CminusH':True,
 'f_zero_reduced_to_pinned_fixed_Szero_empty':True,'h_t_both_units_derived_without_other_coefficient_exceptions':True,
 'quadric_f_squared_relation':'(4-h*t^2)*f^2=h*t^2','P_after_relation':'4*t^3',
 'cleared_Phi12':'4*h*t^4*(2*h+t)*(4-h*t^2)',
 'cleared_Phi0_at_t_minus2h':'512*h^3*(h^3-1)^2',
 'telescope_quotients_verified_for_P_and_both_Phi':True,
 'remaining_unclassified_Szero_candidates_H_zero':True,'AS_sufficiency_or_global_AS4_completion':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
