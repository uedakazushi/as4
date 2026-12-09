"""Global Sunit Punit criterion and complete isomorphism invariants restricted to AS members.

AS sufficiency of the parameter surface is not asserted. The original
source tensors, full normalizer action and Pfaffian resultant are replayed.
"""
from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model

def verify_full_normalizer(root):
 st=time.monotonic();m=construct_homogeneous_candidate_model(root);ctx,S,C,f,I,H,y,x,V,red,param,zero,one,Qh,Rh,d=[m[k]for k in ['ctx','S','C','f','I','H','y','x','V','red','param','zero','one','Qh','Rh','d']]
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));raw=[red(sum((param(t)*v for t,v in zip(row,V)),zero))for row in ref['reflection_T']]
 assert raw[4]==H*S and red(raw[5]+f*I)==zero
 sub=[raw[4],raw[6],raw[5],H,I,x]
 assert all(not red(v.compose(*sub)-w)for v,w in zip(V,raw));assert not red(x.compose(*sub)-y)
 
 records=[]
 for name,G in [('Q',Qh),('R',Rh)]:
  G=red(G.compose(*sub));coefC2=G.compose(zero,one,zero,I,H,y);lam=red(coefC2*I**4/4);U=red(G-lam*Qh)
  coef=U.compose(one,one,zero,I,H,y)-U.compose(one,zero,zero,I,H,y)-U.compose(zero,one,zero,I,H,y)
  assert not red(d*U-coef*Rh);records.append({'quadric':name,'lambda':str(lam),'mu_times_d':str(red(coef))})
 weights=[0,4,1,2,4,4];fw=[5,1,0,3,2,4,5,2,1,1,0,3];pairs=list(itertools.combinations(range(12),2));family=m['family'];vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in family['compact_free_rows']];assert vc[4]==3
 for j,v in enumerate(V):assert all(sum(a*b for a,b in zip(ex,weights))%6==(vc[j]-3)%6 for ex in v.monoms())
 
 M=m['M'];ss=[[zero]*6 for _ in range(16)];kk=[[zero]*6 for _ in range(16)]
 for n,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2)]]):
  for at,v in entries:ss[at][n]=v
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=one;kk[4*b+a][n]=-one
 WR=[];WI=[]
 for a,b in itertools.product(range(16),repeat=2):
  real=zero;imag=zero
  for i,j in itertools.product(range(6),repeat=2):
   real+=ss[a][i]*M[i][j]*ss[b][j]-kk[a][i]*M[i+6][j+6]*kk[b][j]
   imag+=ss[a][i]*M[i][j+6]*kk[b][j]+kk[a][i]*M[i+6][j]*ss[b][j]
  WR.append(red(real));WI.append(red(imag))
 perm=[3,2,1,0];gw=[0,5,2,1]
 for a,b,c,e in itertools.product(range(4),repeat=4):
  j=64*a+16*b+4*c+e;k=64*perm[a]+16*perm[b]+4*perm[c]+perm[e]
  assert not red(WR[j].compose(*sub)-WR[k])and not red(WI[j].compose(*sub)-WI[k])
  for v in [WR[j],WI[j]]:assert all(sum(a*b for a,b in zip(ex,weights))%6==(gw[a]+gw[b]+gw[c]+gw[e]-3)%6 for ex in v.monoms())
 assert not red(Qh.compose(*sub)-I**4*Qh) and not red(Rh.compose(*sub)-I**8*Rh)
 return {'status':'PASS_FRESH_ALL12_AND256_NORMALIZER_IDENTITIES','J_raw_S':'H*S','J_raw_C':str(raw[6]),'J_raw_f':'-f/H','normalized_J_C':'-H*C+H*y-2H²-1/H','normalized_J_f':'-f/H²','normalized_J_H':'1/H','normalized_J_y':'x','normalized_J_tensor_scale':'H','normalized_D_tensor_scale':'q³','J_raw_Qh_scale':'H^-4','J_raw_Rh_scale':'H^-8','both_Gaussian_signs_by_separate_real_imag_identities':True,'seconds':time.monotonic()-st}

def verify_Punit_surface_and_invariants(root):
 st=time.monotonic();model=construct_homogeneous_candidate_model(root);old=model['ctx'];S,C,f,I,H,y=old.gens();red=model['red'];oz=old.constant(0);oo=old.constant(1);pa=model['P'].compose(oo,C,f,I,H,y)
 ctx=fmpq_mpoly_ctx.get(('z','c','Iu','J','u','v'));z,c,Iu,J,u,v=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);Pu=zero
 for ex,co in pa.to_dict().items():
  assert ex[0]==0 and ex[2]%2==0
  he=ex[1]+ex[2]-ex[3]+ex[4]-2*ex[5];assert he%3==0;k=int(he//3)
  Pu+=co*c**int(ex[1])*z**int(ex[2]//2)*v**int(ex[5])*(u**k if k>=0 else Iu**(-k))
 back=[f*f*I*I,C*I,I**3,oz,H**3,H*H*y]
 assert not red(Pu.compose(*back)-pa)
 B=8*u*u-10*u*v+3*v*v+6*u-4*v+1;N=16*u*u-10*u*v+v*v+6*u-1
 csol=-(N+B*z)*Iu*J/8;Psub=Pu.compose(z,csol,Iu,J,u,v)
 def clear_units(poly):
  if not poly:return 0,0,poly
  hi=int(max(ex[2]for ex in poly.monoms()));hj=int(max(ex[3]for ex in poly.monoms()));out=zero
  for ex,co in poly.to_dict().items():assert ex[1]==0;out+=co*z**int(ex[0])*u**int(ex[4]+hi-ex[2])*v**int(ex[5])*(u-1)**int(hj-ex[3])
  return hi,hj,out
 hi,hj,Pnum=clear_units(Psub);assert (hi,hj)==(2,2)
 A=-4*u+3*v-1;b=12*u*u-16*u*v+3*v*v+24*u-10*v-1;T=8*u*u-8*u*v+v*v+40*u-6*v+1;F=A*A*z*z+2*b*z+T
 rr=lambda q:divmod(q,Iu*u-1)[1]
 vv=(1+v-u)*Iu
 assert not rr(F.compose(z,c,u,-u*J,Iu,vv)-Iu*Iu*F)
 cb_inv=csol.compose(z,zero,u,-u*J,Iu,vv);cb_expected=v-2*u-1-u*csol
 assert clear_units(cb_inv-cb_expected)[2]==zero
 # Both the quartic surface and the R-linear recovery are bound to the original H-family.
 bb=12*H**6-16*H**5*y+3*H**4*y*y+24*H**3-10*H*H*y-1;TT=8*H**6-8*H**5*y+H**4*y*y+40*H**3-6*H*H*y+1
 JJ=model['A']**2*f**4+2*H*H*bb*f*f+H**4*TT
 assert not red(F.compose(*back)-JJ*I**4)
 Rinv=8*u*(u-1)*c+N+B*z
 assert not red(Rinv.compose(*back)-model['Rh'].compose(oo,C,f,I,H,y)*I*I)
 uv=fmpq_mpoly_ctx.get(('u','v'));U,V=uv.gens();Z=uv.constant(0)
 def coeffs(poly):
  n=int(poly.degrees()[0]);return[uv.from_dict({(int(ex[4]),int(ex[5])):co for ex,co in poly.to_dict().items()if ex[0]==j})for j in range(n+1)]
 pp,ff=coeffs(Pnum),coeffs(F);assert len(pp)==len(ff)==3
 mat=[[Z for _ in range(4)]for _ in range(4)]
 for row in range(2):
  for j,co in enumerate(reversed(pp)):mat[row][row+j]=co
  for j,co in enumerate(reversed(ff)):mat[2+row][row+j]=co
 resultant=Z
 for perm in itertools.permutations(range(4)):
  term=uv.constant((-1)**sum(perm[a]>perm[b]for a in range(4)for b in range(a+1,4)))
  for row,col in enumerate(perm):term*=mat[row][col]
  resultant+=term
 expected=16*U*U*(4*U-3*V+1)**2*(V+1)**4*(U-1)**4*(2*U-V+1)**4
 assert resultant==expected
 # At A=0 the finite Sunit component has P=0 identically; the K boundary is separate.
 vk=(4*u+1)/3;Nk=N.compose(z,c,Iu,J,u,vk);Tk=T.compose(z,c,Iu,J,u,vk);ck=-Nk*Iu*J/8;zk=Tk*J*J/8
 assert rr(A.compose(z,c,Iu,J,u,vk))==zero
 assert b.compose(z,c,Iu,J,u,vk)==-4*(u-1)**2
 finite=Pu.compose(zk,ck,Iu,J,u,vk);assert clear_units(finite)[2]==zero
 # Four global invariant coefficients encode the unordered J pair without a u+1 denominator.
 aa=u+Iu;beta=v+vv;mm=v*vv;mixed=u*vv+Iu*v
 assert not rr(mixed-beta-2+aa)
 invsub=[z,zero,u,-u*J,Iu,vv]
 for value in [aa,beta,mm,z]:assert not rr(value.compose(*invsub)-value)
 assert not red(mm.compose(*back)-model['x']*y)
 xdiff=(u*(1+v-u)**3-v**3)*Iu*Iu
 assert not red(xdiff.compose(*back)-(model['x']**3-y**3))
 delta=((u-v)**2-4*u)*(2*u-v+1)**2*Iu*Iu
 assert not red(delta.compose(*back)-(model['x']**2*y*y-4*model['x']**3-4*y**3+18*model['x']*y-27))
 assert not rr(mm-1-(v-u)*(v+1)*Iu)
 # J fixed invariants require u²=1; u=1 is excluded, u=-1 forces v=-1 and m=1.
 assert vv.compose(z,c,-one,J,-one,v)==-v-2
 return {'status':'PASS_GLOBAL_PUNIT_IFF_ALPHA_NONZERO_AND_FOUR_COMPLETE_AS_MEMBER_INVARIANTS','P_laurent_in_D_invariants':str(Pu),'P_Csol_numerator':str(Pnum),'P_Csol_denominator':'u²(u-1)²','surface_F':str(F),'exact_Sylvester_resultant':str(resultant),'resultant_verified_as_product_of_allowed_units_and_alpha_square':True,'finite_Sunit_alpha_zero_P_identically_zero':True,'source_H_quartic_and_R_recovery_match_surface':True,'J_surface_scale':'u^-2','J_on_invariant_triple':'(u,v,z)->(1/u,(1+v-u)/u,z)','four_complete_invariant_functions':['u+1/u','v+(1+v-u)/u','v*(1+v-u)/u','z'],'all_four_invariant_under_actual_J':True,'invariant_m_equals_xy':True,'class_separation_uses_written_unordered_linear_factor_argument':True,'Aut_AS_if_z_nonzero':'Gm','Aut_AS_if_z_zero':'Gm x mu2','Sunit_and_Szero_AS_families_separate_on_coefficient_open':True,'all_closed_AS_sufficiency_claimed':False,'seconds':time.monotonic()-st}

def verify_global_orbit_surface(root):
 st=time.monotonic();actions=verify_full_normalizer(root);surface=verify_Punit_surface_and_invariants(root)
 return {'status':'PASS_GLOBAL_SUNIT_CANDIDATE_SURFACE_PUNIT_CRITERION_AND_COMPLETE_WITHIN_AS_ISOMORPHISMS','actual_normalizer_tensor_actions':actions,'Pfaffian_criterion_and_complete_AS_member_invariants':surface,'all_closed_AS_parameter_set_determined':False,'original_candidate_scheme_equality_claimed':False,'audit_status':'pending','novelty_status':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
