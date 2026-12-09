"""Entire A0: exclude both qplus roots using actual open/Z0 P and V0 necessary residuals."""
import json,time,signal,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_qplus_all_closed_open_Z_zero_positive_P_and_V_zero_weights.json.gz'

def positive_qplus(fresh,fixed,old_working_unit_texts,target_kind):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;q=k*k+2*k-1;assert fresh['case']=='qplus'and fresh['actual_irreducible_spectral_minimal_polynomial_text']==str(q);a.units=[fmpq_mpoly(t,a.C)for t in old_working_unit_texts];weights=fixed['weights'];assert len(weights)==len(fresh['records'])-1;T=a.bound(fmpq_mpoly(fresh['records'][-1]['actual_normalized_closed_field_source_text'],a.C));A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;D=p*s*(s-1)*(s+1)*(p*s-1)*(p+1)*(k-s*(k*k+k+1))*(A-B*s)*(2*p*p*(k*k+s)+(p-1)*(k*k+1))if target_kind=='open_ALL'else a.o;assert target_kind in ['open_ALL','Z_zero_one'];a.unit(D);total=a.z;records=[]
 for rec,wt in zip(fresh['records'][:-1],weights):
  P=a.bound(fmpq_mpoly(rec['actual_normalized_closed_field_source_text'],a.C));w=a.bound(fmpq_mpoly(wt,a.C));assert not w or all(not mo[0]and mo[3]<2 for mo in w.to_dict());total=a.bound(total+a.pmul(P,w));records.append({'source_index':rec['source_index'],'actual_weight_text':wt})
 target=a.pmul(D,T);difference=a.bound(total-target);quo,rem=divmod(difference,q);assert not rem and a.pmul(quo,q)==difference;out={'all_full_char_zero_actual_P_positive_identity_mod_qplus_exact':True,'target_kind':target_kind,'actual_P_unit_target_text':str(T),'actual_old_workingunit_target_multiplier_text':str(D),'actual_qplus_quotient_text':str(quo),'records':records,'scope':'FULLQQ[h,p,s,k]sumwiVi-D*T=qplus*quotientallcoeffs;DolddeclaredASunit/openALLorZ0one. Noκdenominator/onlyQQnumericconstantsinweights,ALLbothconjugates.'};print('ALL_CLOSED_QPLUS_FULL_POLYNOMIAL_POSITIVE_ACTUAL_P_PASS',target_kind,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True);return finish(out,a,st)

def V_zero_qplus_eta(fresh200map):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=fresh200map;q=k*k+2*k-1;qu=fmpq_poly([-1,2,1]);assert q.factor()[1]==[(q,1)]
 def reduce(P):
  Q,R=divmod(a.bound(P),q);assert a.bound(a.pmul(Q,q)+R)==P;return a.bound(R)
 def mul(P,Q):return reduce(a.pmul(P,Q))
 def inv(P):
  assert P and all(not any(mo[:2])for mo in P.to_dict());pu=fmpq_poly([P.to_dict().get((0,0,j),0)for j in range(int(P.degrees()[2])+1)]);g,u,v=pu.xgcd(qu);assert g==1;im=a.C.from_dict({(0,0,j):z for j,z in enumerate(u.coeffs())});assert mul(P,im)==a.o;return im
 def frac(encoded):
  N,D=a.decode(encoded);assert all(not any(mo[:2])for P in [N,D]for mo in P.to_dict());nr=reduce(N);dr=reduce(D);di=inv(dr);im=mul(nr,di);assert mul(im,dr)==nr;return im,{'actual_old_fraction':encoded,'actual_numerator_mod_qplus_text':str(nr),'actual_denominator_mod_qplus_text':str(dr),'actual_denominator_inverse_text':str(di),'actual_image_text':str(im)}
 cv,cr=frac(x['actual_c_image']);mv,mr=frac(x['actual_m_image_on_Q_unit']);R=fmpq_mpoly(x['actual_c_linear_necessary_text'],a.C);H=fmpq_mpoly(x['actual_m_c_bilinear_necessary_text'],a.C);base=fmpq_mpoly(x['actual_remaining_base_necessity_text'],a.C)
 def value(P):
  dm=int(P.degrees()[0]);mco=[]
  for mi in range(dm+1):
   Pm=a.C.from_dict({mo:v for mo,v in P.to_dict().items()if mo[0]==mi})
   if not Pm:mco.append(a.z);continue
   dc=int(Pm.degrees()[1]);vv=a.z
   for ci in range(dc,-1,-1):vv=reduce(mul(vv,cv)+reduce(a.C.from_dict({(0,0,mo[2]):v for mo,v in Pm.to_dict().items()if mo[1]==ci})))
   mco.append(vv)
  v=a.z
  for co in reversed(mco):v=reduce(mul(v,mv)+co)
  return v
 R1=a.C.from_dict({(0,0,mo[2]):v for mo,v in R.to_dict().items()if mo[1]==1});R1v=reduce(R1);R1i=inv(R1v);HM=a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in H.to_dict().items()if mo[0]==1});HMv=value(HM);HMi=inv(HMv);assert value(R)==a.z and value(H)==a.z;eta=value(base);assert eta;etainv=inv(eta);print('V0_QPLUS_CLOSED_RATIONAL_MAPS','c',cv,'m',mv,'eta',eta,flush=True);out={'status':'ALL_BOTH_QPLUS_CLOSED_PROPER_V_ZERO_ORIGINAL_AS_EXCLUDED','actual_c_closed_image':cr,'actual_m_closed_image':mr,'actual_c_linear_necessary_text':str(R),'actual_m_c_bilinear_necessary_text':str(H),'actual_c_linear_coefficient_image_text':str(R1v),'actual_c_linear_coefficient_inverse_text':str(R1i),'actual_m_linear_coefficient_at_c_image_text':str(HMv),'actual_m_linear_coefficient_at_c_inverse_text':str(HMi),'actual_remaining_base_necessary_text':str(base),'actual_base_necessary_nonzero_residual_text':str(eta),'actual_base_residual_inverse_text':str(etainv),'scope':'qplusirreduc2fieldallbothconjugates,200positiveR/HandbaseNec. R1andHMslopefieldunits=>c/munique,rationaldenfieldinverseschecked. BaseNecnonzeroresidualinvertible=>AScontradiction. Notκpointsample/notexpandedeta242.','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('ALL_BOTH_QPLUS_CLOSED_V0_AS_EXCLUSION_NATIVE_PASS',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)
