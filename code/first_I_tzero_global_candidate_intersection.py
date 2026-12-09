"""A projective two-conic model for all geometric candidates on the coefficient open.

The flat length-twelve model is distinguished from the original candidate
scheme. AS sufficiency is not asserted for its general closed points.
"""
from pathlib import Path
import json,gzip,time,itertools,functools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
from first_I_resonant_Sunit_quartic_flat_model import verify_quartic_flat_model

def construct_homogeneous_candidate_model(root):
 root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());quads=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
 ctx=fmpq_mpoly_ctx.get(('S','C','f','I','H','y'));S,C,f,I,H,y=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);unit=H*I-1;red=lambda p:divmod(p,unit)[1];x=I+y*H-H*H
 pc=fmpq_mpoly_ctx.get(('x','y','t'))
 @functools.cache
 def param(text):return red(sum((co*x**int(a)*y**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),zero))
 V=[zero]*12;V[4]=S;V[6]=C;V[5]=f;V[1]=2*H*(y-2*H)*S-2*H*C;V[3]=(y-2*H)*S+2*C;V[8]=-H*C;V[9]=f*I*I;V[11]=(H*y*y-4*H**3-3)*S-2*H*(H+y)*C;p=2*f*I
 V[7]=red(x*f+y*V[9]-(x*y+1)*p/4);V[0]=red((x*y+3)*p/2-2*x*f-2*y*V[9]);rows=[[param(q)for q in row]for row in family['linear_rows']]
 assert rows[1][2]==fmpq(2,3)and rows[2][10]==one
 V[2]=red(-sum((co*V[k]for k,co in enumerate(rows[1])if k!=2),zero)*fmpq(3,2));V[10]=red(-sum((co*V[k]for k,co in enumerate(rows[2])if k!=10),zero));assert all(not red(sum((co*v for co,v in zip(row,V)),zero))for row in rows)
 vc=fmpq_mpoly_ctx.get(tuple('v'+str(k)for k in range(12))+('x','y','t'));texts=quads['known_six_quadrics']+[r['quadric']for r in quads['records']]+[quads['reflected_quadric']]
 Q=[red(fmpq_mpoly(q.replace('**','^'),vc).compose(*V,x,y,zero))for q in texts];M=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  M[a][b]=red(sum((param(q)*v for q,v in zip(row,V)),zero));M[b][a]=-M[a][b]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return red(sum(((-1)**(k+1)*M[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),zero))
 P=pf(tuple(range(6)));Phi=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)]
 a=(H-y)*(2*H**3-H*H*y+1);DH=2*H**3-H*H*y+1;A=-4*H**3+3*H*H*y-1;d=8*H**4*(H**3-1)
 N0=16*H**8-10*H**7*y+H**6*y*y+6*H**5-H*H;B=8*H**6-10*H**5*y+3*H**4*y*y+6*H**3-4*H*H*y+1
 q1=12*H**5-4*H**4*y;q0=10*H**6-7*H**5*y+H**4*y*y+5*H**3-H*H*y
 Qh=4*H**4*C*C+q1*C*S+q0*S*S+a*f*f;Rh=d*C*S+N0*S*S+B*f*f
 assert B==-A*DH
 assert V[1]==2*H*(V[3]-3*V[6])
 return locals()

def verify_global_candidate_intersection(root):
 st=time.monotonic();root=Path(root);m=construct_homogeneous_candidate_model(root);ctx,S,C,f,I,H,y,x,red,Q,Phi,P,Qh,Rh,a,DH,A,d,N0,B,q1,q0,V,zero,one=[m[k]for k in ['ctx','S','C','f','I','H','y','x','red','Q','Phi','P','Qh','Rh','a','DH','A','d','N0','B','q1','q0','V','zero','one']]
 def affine(poly):return poly.compose(one,C,f,I,H,y)
 qa,phia,pa=[affine(q)for q in Q],[affine(q)for q in Phi],affine(P);q,r=affine(Qh),affine(Rh)
 old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));sources,oldP=sources_from_original(root,old)
 im=[2*H*(y-2*H-C),H,C,-H*C,f,f*I*I,2*f*I,H*y*y-4*H**3-2*H*(H+y)*C-3,x,y]
 assert qa+phia==[red(t.compose(*im))for t in sources[:30]] and pa==red(oldP.compose(*im))
 for qi in Q:
  k=red(qi.compose(zero,one,zero,I,H,y)*I**4/4);assert not red(qi-k*Qh)
 R2=red(-((H-y)*r+A*q)*I*I/2)
 assert len(R2)==17 and all(ex[0]==ex[2]==ex[3]==0 for ex in R2.monoms())
 b=q-a*f*f;rhs=-b;quad=a*f*f-rhs
 def hom(poly,degree):
  out=zero
  for ex,co in poly.to_dict().items():
   assert ex[0]==0 and ex[1]+ex[2]<=degree;ee=list(ex);ee[0]=degree-ee[1]-ee[2];out+=ctx.from_dict({tuple(ee):co})
  return out
 def clear_I(poly):
  if not poly:return 0,poly
  n=int(max(ex[3]for ex in poly.monoms()));out=zero
  for ex,co in poly.to_dict().items():ee=list(ex);ee[4]+=n-ee[3];ee[3]=0;out+=ctx.from_dict({tuple(ee):co})
  assert not red(H**n*poly-out)
  return n,out
 records=[]
 for k,(ph,phh)in enumerate(zip(phia,Phi)):
  num=zero;quot=zero
  for ex,co in ph.to_dict().items():
   n=ex[2]//2;assert n<=2;ee=list(ex);ee[2]%=2;base=ctx.from_dict({tuple(ee):co});num+=base*rhs**n*a**(2-n)
   quot+=base*a**(2-n)*sum(((a*f*f)**(n-1-j)*rhs**j for j in range(n)),zero)
  num=red(num);assert not red(a*a*ph-num-quad*quot)
  power,nc=clear_I(num);u,rem=divmod(nc,R2);assert not rem
  cq=red(2*H**(power+2)*quot-A*u);cr=-(H-y)*u
  assert not red(2*H**(power+2)*a*a*ph-q*cq-r*cr)
  assert not red(2*H**(power+2)*a*a*phh-Qh*hom(cq,2)-Rh*hom(cr,2))
  records.append({'Phi':k,'H_power':power,'exact_homogeneous_membership_identity':True})
 # The existing f=0 identity is read-only and is re-bound to the same original affine model.
 oldslug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_all_closed_AS_complete';ip=json.loads((root/'research_inputs'/(oldslug+'.json')).read_text())
 with gzip.open(root/ip['quartic_model_literals'],'rt')as fp:lit=json.load(fp)
 necessary=verify_quartic_flat_model(root,lit)
 # Source-bound global quartic eliminant and the primitive leading-coefficient boundary.
 N=-(N0+B*f*f);bb=12*H**6-16*H**5*y+3*H**4*y*y+24*H**3-10*H*H*y-1;T=8*H**6-8*H**5*y+H**4*y*y+40*H**3-6*H*H*y+1
 J=A*A*f**4+2*H*H*bb*f*f+H**4*T;qq0=q-4*H**4*C*C-q1*C
 assert 4*H**4*N*N+q1*N*d+qq0*d*d==4*H**4*DH*DH*J
 ys=(4*H**3+1)*I*I/3
 assert not red(A.compose(S,C,f,I,H,ys))
 assert not red(bb.compose(S,C,f,I,H,ys)+4*(H**3-1)**2)
 # Homogeneous boundary: the literal original K-family, including its principal Pfaffian.
 kc=fmpq_mpoly_ctx.get(('r','I','J','H'));rr,ii,jj,hh=kc.gens();uu=hh**3;zz=kc.constant(0);oo=kc.constant(1);yy=(4*uu+1)*ii*ii/3;ff=3*rr*uu*jj
 boundary=[zz,-oo,ff,ii,hh,yy]
 def boundary_clear(poly):
  if not poly:return poly
  hi=int(max(ex[1]for ex in poly.monoms()));hj=int(max(ex[2]for ex in poly.monoms()));out=zz
  for ex,co in poly.to_dict().items():out+=co*rr**int(ex[0])*hh**int(ex[3]+hi-ex[1])*(uu+1)**int(hj-ex[2])
  return divmod(out,rr*rr-2)[1]
 assert all(not boundary_clear(q.compose(*boundary))for q in Q+Phi+[Qh,Rh])
 BP=P.compose(*boundary);assert not boundary_clear(BP+96*uu*(uu-1)*jj)
 BV=[v.compose(*boundary)for v in V]
 assert not boundary_clear(BV[1]-2*hh)and not boundary_clear(BV[8]-hh)and not boundary_clear(BV[3]+2)
 assert not boundary_clear(BV[9]-ff*ii*ii)and not boundary_clear(BV[0]+2*BV[7]-2*ff*ii)
 return {'status':'PASS_GLOBAL_ORIGINAL_GEOMETRIC_CANDIDATE_TWO_CONIC_MODEL_AND_K_BOUNDARY','fresh_original_global_3L_N_Q15_Phi15_and_P':True,'affine_sources_match_pinned_original_Sunit_constructor':True,'all15_homogeneous_Q_are_scalar_multiples_of_Qh':True,'all15_original_homogeneous_Phi_explicit_membership_in_Qh_Rh':records,'fzero_R_necessity_uses_fixed_locus_Gamma_parent_and_replayed_1095_term_identity':necessary,'global_quartic_eliminant_exact':True,'leading_quartic_Azero_implies_b_nonzero':True,'boundary_exact_original_Kfamily_all30equations_and_P':True,'boundary_P':'-96*u*(u-1)/(u+1)','H_recovers_from_two_original_coordinate_charts':True,'finite_flat_degree_12_model_uses_written_two_conic_fiber_argument':True,'original_candidate_scheme_equality_claimed':False,'all_closed_AS_sufficiency_claimed':False,'audit_status':'pending','novelty_status':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
