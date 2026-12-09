"""Exact node gluing and separation data for the three finite resonant AS families."""
from pathlib import Path
import json,time,functools,itertools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,complete_norm
from first_I_resonant_third_degree2_Koszul import decode
from first_I_tzero_resonant_quartic import build_candidate,original_tensors

def verify_finite_crossfamily_gluing(root,degree40,other_literals):
 st=time.monotonic();src=construct_third_model(root)
 B,K,E,F,W,R=[src[k]for k in ['B','K','E','F','W','R']];C,P=compact_recovery(src)
 r=K.generator;alpha=3+2*r;delta=3-2*r
 @functools.cache
 def at1leaf(real,imag,den):
  def pp(ss):return sum((K(int(co.numerator))/int(co.denominator)for e,co in fmpq_mpoly(ss,B.context).to_dict().items()),K.zero)
  return(pp(real)+K(S.I)*pp(imag))/pp(den)
 def evleaf(v):return at1leaf(str(v.real),str(v.imag),str(v.den))
 def evK(v):return evleaf(v.a)+r*evleaf(v.b)
 def run(Yval,sign):
  assert Yval*Yval==evK(E.square)
  cb=25-35*r/2;bb=delta**3;tt=r/(2*delta**2)
  assert (5/cb)*(1+cb+bb)==K(25) and tt*Yval*(1-bb)==sign*70*r
  def evE(v):return evK(v.a)+Yval*evK(v.b)
  sq=evE(F.square)
  if sq:J=IteratedQuadraticAlgebra(K,sq);eta=J.generator
  else:J=K;eta=K.zero
  def evF(v):return J(evE(v.a))+eta*J(evE(v.b))
  ww=[evF(v)for v in W];cc=[[evF(v)for v in row]for row in C]
  model=build_candidate(root,K,delta,r);assert model['x']==K(7)and model['y']==K(7)
  if sign<0:
   assert not sq;target=original_tensors(model,K)[0]['tensor'];assert ww==target
   print('PASS_THIRD_X25_MINUS70R_EQUALS_FZERO_U_DELTA_CUBED_ALL256',time.monotonic()-st,flush=True)
   return
  fam=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
  def split(text):
   out={(2,0):K.zero,(1,0):K.zero,(0,2):K.zero,(0,0):K.zero}
   for(es,ef,eh,ey,et),co in fmpq_mpoly(text,qc).to_dict().items():
    if not et:out[(int(es),int(ef))]+=K(int(co.numerator))/int(co.denominator)*delta**int(eh)*7**int(ey)
   return[out[e]for e in[(2,0),(1,0),(0,2),(0,0)]]
  (a1,b1,c1,d1),(a2,b2,c2,d2)=[split(ss)for ss in fam['quadrics']];assert not d2
  A=a1*c2-a2*c1;BB=b1*c2-b2*c1;sother=-BB/A-model['V'][4];f2=((a2*b1-a1*b2)*sother+a2*d1)/A;assert f2==sq and cc[0][5]==J(sother)
  def evalp(text,names,values):
   ctx=fmpq_mpoly_ctx.get(tuple(names));out=J.zero
   for es,co in fmpq_mpoly(text,ctx).to_dict().items():
    v=J(int(co.numerator))/int(co.denominator)
    for j,e in enumerate(es):v*=values[j]**int(e)
    out+=v
   return out
  H=J(delta);ss=J(sother);yy=J(7);xx=J(7);aux=lambda text:evalp(text,['hh','v4','v5','x','y','t'],[H,ss,eta,xx,yy,J.zero]);den=aux(fam['auxiliary_denominator']);uu,gg,jj=[aux(q)/den for q in fam['auxiliary_numerators']];V=[J.zero]*12;V[4]=ss;V[5]=eta;V[7]=gg;V[9]=jj;V[11]=J.one;V[1]=2*H*((yy-2*H)*ss+uu);V[3]=(yy-2*H)*ss-2*uu;V[6]=-uu;V[8]=H*uu
  par=lambda text:evalp(text,['x','y','t'],[xx,yy,J.zero])
  for idx,row in zip(fam['linear_solved_coordinates'],fam['linear_rows']):
   co=[par(q)for q in row];V[idx]=-sum((co[j]*V[j]for j in range(12)if j!=idx),J.zero)/co[idx]
  ct=[[J.zero]*12 for _ in range(12)]
  for row,(i,j)in zip(fam['global_kernel_numerator'],itertools.combinations(range(12),2)):
   ct[i][j]=sum((par(q)*v for q,v in zip(row,V)if q!='0'),J.zero);ct[j][i]=-ct[i][j]
  assert ct==cc
  Z,O=J.zero,J.one;half=O/2;frame=[[Z]*12 for _ in range(16)]
  sym=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,xx),(2,yy/2),(8,yy/2)]]
  for col,entries in enumerate(sym):
   for row,co in entries:frame[row][col]=co
  for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=J(S.I);frame[4*j+i][col]=-J(S.I)
  LC=[[sum((frame[i][j]*ct[j][kk]for j in range(12)if frame[i][j]and ct[j][kk]),Z)for kk in range(12)]for i in range(16)]
  target=[sum((LC[i][kk]*frame[j][kk]for kk in range(12)if LC[i][kk]and frame[j][kk]),Z)for i in range(16)for j in range(16)];assert ww==target
  print('PASS_THIRD_X25_PLUS70R_EQUALS_OTHER_S_U_DELTA_CUBED_ALL256',time.monotonic()-st,flush=True)
 run(-10*(r-1),-1);run(10*(r-1),1)
 u=K(B(S.Symbol('u')));b=delta**3;kappa=(40*r-57)/7;L=1+alpha
 assert full_norm(b*(b-1)*(b-kappa)*(b-delta)*(b+delta)*(b-delta**2))
 assert full_norm(kappa*(kappa-1)*(kappa-delta)*(kappa+delta)*(kappa-delta**2))
 # Only xy=17 can make the three marked roots collide. It is globally excluded.
 xy=9+alpha*L*(u+b/u)
 assert xy-17==alpha*L*(u-delta)*(u-delta**2)/u
 # Third homogeneous S coordinate: off B14 zeros only on B4; proper B14 S is a unit.
 ss=F(u*u)*C[0][5];sn,sd=complete_norm(ss);U=qqpoly('u');B4=qqpoly('u^4-120*u^3+270*u^2-120*u+1')
 B14=next(qqpoly(q)for q in degree40['degree40_factors']if qqpoly(q).degree()==14)
 expected=U**32*B4**4;assert sn/sn.leading_coefficient()==expected/expected.leading_coefficient()
 assert sd/sd.leading_coefficient()==B14**4/B14.leading_coefficient()**4
 nn,dd=complete_norm(ss/W[1]);assert nn.gcd(B14).degree()==0 and dd.gcd(B14).degree()==0
 assert B4.gcd((U-1)*qqpoly('u^2-198*u+1')).degree()==0
 # Fixed family: the exact homogeneous fourth coordinate is 4h^3.
 zs=S.Symbol('z');BZ=GaussianMultivariateFunctionField(zs);KZ=IteratedQuadraticAlgebra(BZ,2);z=KZ(BZ(zs));rz=KZ.generator
 fixed=build_candidate(root,KZ,z,rz);D=(64+44*rz)*z**6+4*z**3+20*rz-28
 assert D*fixed['V'][4]==4*z**3
 # The already source-certified primitive second-family coordinates give a global S divisor.
 cc=(835-592*rz)/2116;kap=(40*rz-57)/7;aa=(1273-900*rz)/2116;dz=3-2*rz
 U4=decode(other_literals['primitive_compact_coordinates'][4],KZ)
 assert U4==(z*z-aa)*(z*z-cc)**2*(z*z-cc*kap)
 assert (aa-cc*kap)/(aa-cc)==dz**2
 assert full_norm(cc*kap*aa*(kap-1)*(aa-cc)*(aa-cc*kap))
 # z=infinity has degree8 leading coefficient one; z=0 has nonzero value.
 assert full_norm(aa*cc**3*kap)
 print('PASS_GLOBAL_HOMOGENEOUS_S_DIVISORS_AND_MARKED_ROOT_SEPARATION_DATA',time.monotonic()-st,flush=True)
 return {'status':'PASS_THREE_FINITE_RESONANT_FAMILY_EXACT_GLUING_AND_SEPARATION_AUDIT',
  'fresh_original_third_source':True,'node_projection_x_y_7_7':True,
  'all256_third_X25_minus70r_equals_fixed_fzero_u_delta_cubed':True,
  'all256_third_X25_plus70r_equals_other_s_u_delta_cubed':True,
  'fixed_and_other_s_homogeneous_S_nonzero_on_all_finite_AS':True,
  'third_S_zero_support_B4_and_proper_B14_S_unit':True,
  'three_marked_roots_distinct_off_xy17':True,'all_gluing_parameter_points_distinct_and_allowed':True,
  'new_exact_crossfamily_pairs':[['Eprime(25,-70r)','F(delta^3)'],['Eprime(25,70r)','O(delta^3)']],
  'parent_fixed_other_s_pairs':[['F(1)','O(1)'],['F(kappa)','O(kappa)']],
  'all_other_crossfamily_identifications_excluded_uses_written_normalization_and_H_recovery_argument':True,
  'original_closed_candidate_exhaustion_or_u0_infinity_not_claimed':True,'seconds':time.monotonic()-st}
