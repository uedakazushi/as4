"""Proper open VZ-unit: positive quadratic frames outside a finite leading boundary."""
import json,time,resource,signal
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def Mpc_source(retained195):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','p','c','k'));m,p,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;old=fmpq_mpoly_ctx.get(('n','r','c','k'));x=retained195['fresh_smaller_parameter_necessities_and_actual_P_unit_target'];t=k*k+1;nnum=m+2*p-2*c-3*p*t;Nim=a.norm(nnum,t);Rim=a.norm(p,c);A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;Vnum=A*p-B*c;Z=2*p*p*k*k+2*p*c+(p-1)*t;Knum=p*k-c*(k*k+k+1);rawunits=[m,p,c,c-1,p-c,p+c,k,k-1,k+1,t,k*k-2*k-1,Knum,p+1,nnum,nnum-t,nnum+t,nnum-3*t,Vnum,Z];units=[];factors=[]
 for raw in rawunits:
  sc,ff=raw.factor();back=a.C.constant(sc)
  for f,e in ff:
   for j in range(e):back=a.pmul(back,f)
   fm=f/f.leading_coefficient()
   if fm not in units:units.append(fm)
  assert back==raw;factors.append({'actual_unit_text':str(raw),'factors':[(str(f),int(e))for f,e in ff]})
 a.units=units;records=[];mapped=[];status='RUNNING';error=None;current=None
 try:
  for idx,text in enumerate([retained195['fresh_M_unit_phase_and_original_parameter_necessities']['necessary_scalar_texts'][4]]+x['necessary_scalar_texts']+[x['actual_P_unit_target_text']]):
   current=idx;P=fmpq_mpoly(text,old)
   if not P:mapped.append('0');records.append({'source_index':idx,'actual_source_text':'0'});continue
   ndegree=int(P.degrees()[0]);coeffs=[]
   for ni in range(ndegree+1):
    Cn=old.from_dict({mo:q for mo,q in P.to_dict().items()if mo[0]==ni})
    if not Cn:coeffs.append(a.Z);continue
    rdegree=int(Cn.degrees()[1]);rc=[a.poly(a.bound(a.C.from_dict({(0,0,mo[2],mo[3]):q for mo,q in Cn.to_dict().items()if mo[1]==ri})))for ri in range(rdegree+1)];v=rc[-1]
    for ri in range(rdegree-1,-1,-1):v=a.add(a.mul(v,Rim),rc[ri])
    coeffs.append(v)
   v=coeffs[-1]
   for ni in range(ndegree-1,-1,-1):v=a.add(a.mul(v,Nim),coeffs[ni])
   a.unit(v[1]);Q=v[0];U=a.o
   for f in units:
    while Q and not Q.is_constant()and not Q%f:Q=Q//f;U=a.pmul(U,f)
   assert a.pmul(Q,U)==v[0];a.unit(U);scale=a.norm(v[1],U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(Q);mapped.append(str(Q));records.append({'source_index':idx,'actual_old_n_r_c_k_source_text':text,'actual_M_p_c_image':a.encode(v),'actual_workingunit_scale':a.encode(scale),'actual_source_text':str(Q)});print('PROPER_OPEN_VZ_MPC_SOURCE',idx,Q.degrees(),len(Q.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  status='ALL_PROPER_OPEN_VZ_M_P_C_ACTUAL_Q_P_SOURCES_NATIVE_PASS'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);Q0=fmpq_mpoly(mapped[0],a.C);bar=a.C.from_dict({mo:q for mo,q in Q0.to_dict().items()if mo[0]==0});ff=bar.factor();print('PROPER_MPC_M0_SECTION',bar.degrees(),len(bar.to_dict()),[(str(f),int(e))for f,e in ff[1]],flush=True)
  try:a.unit(bar);barunit=True
  except AssertionError:barunit=False
  out={'status':status,'error':error,'actual_n_image':a.encode(Nim),'actual_r_image':a.encode(Rim),'source_texts':mapped[:-1]if not error else mapped,'actual_P_unit_target_text':mapped[-1]if not error else None,'actual_reference_M0_section_text':str(bar),'reference_M0_section_is_AS_unit':barunit,'working_units_factorizations':factors,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_OPEN_VZ_MPC_SOURCE_FINISH',status,error,'M0_AS_unit',barunit,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']

 return finish(out,a,st)

def M_adic_sources(Mpcfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','p','c','k'));ell,p,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;x=Mpcfresh;units=[]
 for rec in x['working_units_factorizations']:
  for s,e in rec['factors']:
   f=fmpq_mpoly(s,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 a.units=units;base=fmpq_mpoly(x['source_texts'][0],a.C);co=lambda poly,j:a.C.from_dict({(0,mo[1],mo[2],mo[3]):q for mo,q in poly.to_dict().items()if mo[0]==j});bar=co(base,0);a.unit(bar);texts=x['source_texts']+[x['actual_P_unit_target_text']];records=[];status='RUNNING';error=None;current=None

 def normal(v,ops):
  for idx,f in enumerate(units):
   while v[0]and not v[0].is_constant()and not v[0]%f:
    q=v[0]//f;assert a.pmul(q,f)==v[0];old=v;v=a.norm(q,v[1]);ops.append({'op':'divide_workingunit','unit_index':idx,'actual_old_fraction':a.encode(old),'actual_new_fraction':a.encode(v)})
  return v
 try:
  for idx in [1,15,11,2,5,6,7,8,9,12,13,14]:
   current=idx;P=a.bound(fmpq_mpoly(texts[idx],a.C));v=a.poly(P);ops=[]
   for iteration in range(8):
    if not v[0]or v[0].degrees()[0]<3:break
    old=v;rho=a.norm(co(v[0],0),a.pmul(v[1],bar));a.unit(rho[1]);assert all(not mo[0]for f in rho for mo in f.to_dict());R=a.sub(v,a.mul(rho,a.poly(base)));q,rem=divmod(R[0],ell);assert not rem and a.pmul(q,ell)==R[0];v=a.norm(q,R[1]);assert a.add(a.mul(a.poly(ell),v),a.mul(rho,a.poly(base)))==old;ops.append({'op':'positive_M0_Q0_subtraction_and_M_unit_division','actual_old_fraction':a.encode(old),'actual_Q0_weight':a.encode(rho),'actual_before_normalization':a.encode(v)});v=normal(v,ops)
   assert v[0].degrees()[0]<=2;a.unit(v[1]);records.append({'source_index':idx,'actual_M_quadratic_fraction':a.encode(v),'operations':ops});print('PROPER_OPEN_VZ_M_ADIC_ROW',idx,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  status='ALL_PROPER_OPEN_VZ_M_ADIC_QUADRATIC_SOURCES_NATIVE_PASS'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_reference_Q0_text':str(base),'actual_M0_workingunit_text':str(bar),'working_unit_texts':list(map(str,units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_OPEN_VZ_M_ADIC_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']

 return finish(out,a,st)

def scaled_sources(Mfresh,Mpcfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;old=fmpq_mpoly_ctx.get(('m','p','c','k'));x=Mfresh;base=Mpcfresh;units=[];unitmaps=[]
 def image(text):
  P=fmpq_mpoly(text,old);return a.bound(a.C.from_dict({(mo[0],mo[0]+mo[1]+mo[2],mo[2],mo[3]):v for mo,v in P.to_dict().items()}))
 for text in x['working_unit_texts']:
  value=image(text);sc,ff=value.factor();back=a.C.constant(sc)
  for f,e in ff:
   for j in range(e):back=a.pmul(back,f)
   f=f/f.leading_coefficient()
   if f not in units:units.append(f)
  assert back==value;unitmaps.append({'actual_old_unit_text':text,'actual_scaled_image_text':str(value),'factors':[(str(f),int(e))for f,e in ff]})
 a.units=units;records=[]
 def primitive(P):
  U=a.o;oldP=P
  for f in units:
   while P and not P.is_constant()and not P%f:P=P//f;U=a.pmul(U,f)
  assert a.pmul(P,U)==oldP;a.unit(U);return P,U
 Qraw=image(base['source_texts'][0]);Q,Uref=primitive(Qraw);print('SCALED_ACTUAL_H3',Q.degrees(),len(Q.to_dict()),'hp_totaldegree',max(mo[0]+mo[1]for mo in Q.to_dict()),flush=True)
 for rec in x['records']:
  idx=rec['source_index'];P=None
  P=old.from_dict({tuple(mo):fmpq(v)for mo,v in rec['actual_M_quadratic_fraction']['real']});D=old.from_dict({tuple(mo):fmpq(v)for mo,v in rec['actual_M_quadratic_fraction']['den']});v=image(str(P));den=image(str(D));a.unit(den);out,U=primitive(v);records.append({'source_index':idx,'actual_scaled_source_text':str(out),'actual_removed_unit_text':str(U),'actual_old_numerator_text':str(P),'actual_denominator_image_text':str(den)});print('SCALED_H_P_S_ROW',idx,out.degrees(),len(out.to_dict()),'hp_totaldegree',max(mo[0]+mo[1]for mo in out.to_dict()),flush=True)
 out={'status':'ALL_PROPER_OPEN_VZ_H_P_S_SCALED_QUADRATIC_MODULE_NATIVE_PASS','actual_scaled_reference_H3_text':str(Q),'actual_reference_removed_unit_text':str(Uref),'working_unit_texts':list(map(str,units)),'actual_working_unit_maps':unitmaps,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('SCALED_H_P_S_MODULE_PASS',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def LC_p_adic_constants(scaledfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;x=scaledfresh;a.units=[fmpq_mpoly(t,a.C)for t in x['working_unit_texts']];J=s*k*k+s*k-k+1;a.units.append(J);lcrows=[];owners=[]
 for idx in [1,11,2,5,6]:
  P=fmpq_mpoly(next(r['actual_scaled_source_text']for r in x['records']if r['source_index']==idx),a.C);L=a.C.from_dict({(0,mo[1],mo[2],mo[3]):v for mo,v in P.to_dict().items()if mo[0]==2});power=int(min(mo[1]for mo in L.to_dict()));L=L//p**power;lcrows.append(L);owners.append(idx)
 ref=lcrows[0];co=lambda P,j:a.C.from_dict({(0,0,mo[2],mo[3]):v for mo,v in P.to_dict().items()if mo[1]==j});assert ref.degrees()[1]==1;bar=co(ref,0);a.unit(bar);records=[];status='RUNNING';error=None;g=None;current=None

 def normal(v):
  U=a.o;old=v
  for f in a.units:
   while v[0]and not v[0].is_constant()and not v[0]%f:v=a.norm(v[0]//f,v[1]);U=a.pmul(U,f)
  assert a.mul(v,a.poly(U))==old;a.unit(U);return v,U
 try:
  for idx,F in zip(owners[1:],lcrows[1:]):
   current=idx;v=a.poly(F);ops=[]
   for iteration in range(8):
    if not v[0]or v[0].degrees()[1]<=0:break
    old=v;rho=a.norm(co(v[0],0),a.pmul(v[1],bar));a.unit(rho[1]);assert all(not mo[0]and not mo[1]for P in rho for mo in P.to_dict());R=a.sub(v,a.mul(rho,a.poly(ref)));q,rem=divmod(R[0],p);assert not rem and a.pmul(q,p)==R[0];v=a.norm(q,R[1]);assert a.add(a.mul(a.poly(p),v),a.mul(rho,a.poly(ref)))==old;v,U=normal(v);ops.append({'actual_old_fraction':a.encode(old),'actual_reference_weight':a.encode(rho),'actual_divided_AS_unit_text':str(U),'actual_new_fraction':a.encode(v)})
   assert v[0].degrees()[1]<=0;a.unit(v[1]);g=v[0]if g is None else g.gcd(v[0]);records.append({'source_index':idx,'actual_parameter_constant_fraction':a.encode(v),'operations':ops});print('M2_LC_P_ADIC_CONSTANT',idx,v[0].degrees(),len(v[0].to_dict()),'factors',[(str(f)if len(f.to_dict())<15 else str(f.degrees())+'_'+str(len(f.to_dict())),int(e))for f,e in v[0].factor()[1]],'prefixgcd',g.degrees(),len(g.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  status='M2_LC_ALL_P_ADIC_CONSTANTS_NATIVE_PASS_CONDITIONAL_J_UNIT'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_reference_LC1_text':str(ref),'actual_reference_p0_section_unit_ON_J_UNIT':str(bar),'conditional_J_unit_text':str(J),'records':records,'actual_gcd_all_parameter_constant_numerators_text':str(g)if g is not None else None,'working_unit_texts':list(map(str,a.units)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('M2_LC_P_ADIC_CONSTANTS_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']

 return finish(out,a,st)

def J_boundary(LCfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;x=LCfresh;ref=fmpq_mpoly(x['actual_reference_LC1_text'],a.C);A=a.C.from_dict({(0,0,mo[2],mo[3]):v for mo,v in ref.to_dict().items()if mo[1]==1});B=a.C.from_dict({(0,0,mo[2],mo[3]):v for mo,v in ref.to_dict().items()if mo[1]==0});sim=a.norm(k-1,k*(k+1));pureunits=[k,k-1,k+1,k*k+1,k*k-2*k-1];a.units=pureunits;unitrecords=[]
 def image(P):
  if not P:return a.Z
  deg=int(P.degrees()[2]);co=[a.poly(a.C.from_dict({(mo[0],mo[1],0,mo[3]):v for mo,v in P.to_dict().items()if mo[2]==j}))for j in range(deg+1)];v=co[-1]
  for j in range(deg-1,-1,-1):v=a.add(a.mul(v,sim),co[j])
  return v
 baseA=(k*k-1)*(k**3-k*k+3*k-1);baseB=k**6+k**5+4*k**4+4*k**3+3*k*k-k
 for u in[s,s-1,s+1,k-s*(k*k+k+1),baseA-baseB*s]:
  v=image(u);assert v[0];sc,ff=v[0].factor();back=a.C.constant(sc)
  for f,e in ff:
   for j in range(e):back=a.pmul(back,f)
   f=f/f.leading_coefficient()
   if f not in pureunits:pureunits.append(f)
  assert back==v[0];unitrecords.append({'actual_old_coefficient_workingunit_text':str(u),'actual_J0_image':a.encode(v)})
 a.units=pureunits;Ai=image(A);Bi=image(B);assert not Bi[0];print('LC_J0_A',Ai[0].factor(),Ai[1].factor(),flush=True)
 try:a.unit(Ai[0]);a.unit(Ai[1]);Aunit=True
 except AssertionError:Aunit=False
 records=x['records'];totals=[]
 for rec in records[:2]:
  P,D=a.decode(rec['actual_parameter_constant_fraction']);totals.append(int(max(sum(mo)for mo in P.to_dict())))
 out={'status':'J_ZERO_HAS_NO_COMMON_M2_LEADING_ZERO'if Aunit else'J_ZERO_A_NOT_PROVEN_UNIT','actual_s_image':a.encode(sim),'actual_A_J0_image':a.encode(Ai),'actual_B_J0_image':a.encode(Bi),'actual_conditional_coefficient_workingunit_images':unitrecords,'actual_two_p_adic_parameter_necessary_total_degrees':totals,'candidate_bound_if_J0_empty':6*totals[0]*totals[1],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('M2_LC_J_BOUNDARY_FINISH',out['status'],totals,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def finite_bad_leading(LCfresh,Jfresh):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;a.units=[fmpq_mpoly(t,a.C)for t in LCfresh['working_unit_texts']];assert Jfresh['status']=='J_ZERO_HAS_NO_COMMON_M2_LEADING_ZERO';ref=a.bound(fmpq_mpoly(LCfresh['actual_reference_LC1_text'],a.C));co=lambda P,j:a.bound(a.C.from_dict({(0,0,mo[2],mo[3]):v for mo,v in P.to_dict().items()if mo[1]==j}));assert ref.degrees()[1]==1;A=co(ref,1);B=co(ref,0);a.unit(B);assert a.bound(a.pmul(p,A)+B)==ref;pim=a.norm(-B,A);assert a.add(a.mul(pim,a.poly(A)),a.poly(B))==a.Z;polys=[];records=[]
 for rec in LCfresh['records'][:2]:
  P,D=a.decode(rec['actual_parameter_constant_fraction']);a.unit(D);assert all(not mo[0]and not mo[1]for mo in P.to_dict());dg=int(max(sum(mo)for mo in P.to_dict()));polys.append(P);records.append({'source_index':rec['source_index'],'actual_necessary_s_k_polynomial_text':str(P),'actual_total_degree':dg})
 gcd=polys[0].gcd(polys[1]);assert gcd==a.o;degrees=[r['actual_total_degree']for r in records];assert degrees==[51,55];pairs=degrees[0]*degrees[1];assert pairs==2805;bound=6*pairs;assert bound==16830;total=bound+11460+15480;assert total==43770;out={'all_closed_bad_leading_finite_parameter_bound_exact':True,'records':records,'actual_parameter_polynomial_gcd_text':str(gcd),'actual_low_leading_p_linear_text':str(ref),'actual_p_coefficient_A_text':str(A),'actual_p_zero_coefficient_B_unit_ON_J_UNIT_text':str(B),'actual_unique_p_image_ON_ALL_LC_ZERO':a.encode(pim),'all_closed_bad_leading_parameter_s_k_pair_bound':pairs,'all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_Nak_sign':bound,'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_Nak_sign':total,'logical_denominator_bridge':'OnbadleadingJ0impossiblebyJ_boundary,soJunitandBASunit. ref=p*A+B=0andpunit=>A=-B/pASunitONBADLEADINGONLY. Thusp=-B/Auniqueallclosedwithoutgenericinverse. TwoparamNec51/55gcd1=>2805pairs. ReferenceactualmonicM3threeMroots/uniquephase/2uroots=>16830. Add205closedVZ0finite11460and203Cuendpointfinite15480=>43770exceptionenvelope. OutsideitproperopenVZandatleastonelowM2LCnonzero=>fivequadraticpatchcover/n<=2.'};return finish(out,a,st)

def monic_M3_and_five_conditional_M2_patches(Mpcfresh,Mfresh):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','p','c','k'));m,p,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;units=[]
 for rec in Mpcfresh['working_units_factorizations']:
  for text,e in rec['factors']:
   f=fmpq_mpoly(text,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 a.units=units;co=lambda P,j:a.bound(a.C.from_dict({(0,mo[1],mo[2],mo[3]):v for mo,v in P.to_dict().items()if mo[0]==j}));Q=a.bound(fmpq_mpoly(Mpcfresh['source_texts'][0],a.C));assert Q.degrees()[0]==3;lc=co(Q,3);a.unit(lc);refmonic=[a.norm(co(Q,j),lc)for j in range(4)];assert refmonic[3]==a.O;assert a.total(a.mul(v,a.poly(m**j))for j,v in enumerate(refmonic))==a.norm(Q,lc)
 for num,den in refmonic:a.unit(den)
 patches=[];byidx={r['source_index']:r for r in Mfresh['records']}
 for idx in [1,11,2,5,6]:
  a.units=units.copy();P,D=a.decode(byidx[idx]['actual_M_quadratic_fraction']);a.unit(D);assert P.degrees()[0]==2;L=co(P,2);scalar,ff=L.factor();back=a.C.constant(scalar)
  for f,e in ff:
   for j in range(e):back=a.pmul(back,f)
   f=f/f.leading_coefficient()
   if f not in a.units:a.units.append(f)
  assert back==L;a.unit(L);monic=[a.norm(co(P,j),L)for j in range(3)];assert monic[2]==a.O;assert a.total(a.mul(v,a.poly(m**j))for j,v in enumerate(monic))==a.norm(P,L)
  for num,den in monic:a.unit(den)
  patches.append({'source_index':idx,'scope':'ONLYonthisexplicitpatchactual_M2_LC_nonzero;LCfactorsNOTglobalASunits','actual_M2_necessary_numerator_text':str(P),'actual_M2_leading_coefficient_text':str(L),'actual_monic_M2_coefficients':list(map(a.encode,monic)),'actual_conditional_LC_factorization':[(str(f),int(e))for f,e in ff]})
 out={'all_actual_monic_M3_and_five_conditional_M2_patches_exact':True,'actual_reference_M3_leading_AS_unit_text':str(lc),'actual_reference_monic_M3_coefficients':list(map(a.encode,refmonic)),'patches':patches,'scope':'AllproperopenVZunitreferenceM3monicglobalonpatch. FiveM2chartscoverCOMPLEMENTOFtheircommonleadingzero. NoLCfactorunitclaimedonthecommonzero. Therefiniteparameterboundbycompanionproof,notASempty.'};return finish(out,a,st)

def scaled_and_original_five_leading_equivalence(Mfresh,scaledfresh):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;a.units=[fmpq_mpoly(t,a.C)for t in scaledfresh['working_unit_texts']];oldby={r['source_index']:r for r in Mfresh['records']};newby={r['source_index']:r for r in scaledfresh['records']};records=[]
 for idx in [1,11,2,5,6]:
  encoded=oldby[idx]['actual_M_quadratic_fraction'];assert not encoded['imag'];actual_image=a.bound(a.C.from_dict({(0,int(mo[0])+int(mo[1])+int(mo[2]),int(mo[2]),int(mo[3])):fmpq(v)for mo,v in encoded['real']if mo[0]==2}));rec=newby[idx];P=a.bound(fmpq_mpoly(rec['actual_scaled_source_text'],a.C));assert P.degrees()[0]==2;L=a.bound(a.C.from_dict({(0,mo[1],mo[2],mo[3]):v for mo,v in P.to_dict().items()if mo[0]==2}));U=a.bound(fmpq_mpoly(rec['actual_removed_unit_text'],a.C));assert not U.degrees()[0];a.unit(U);assert a.pmul(U,L)==actual_image;power=int(min(mo[1]for mo in L.to_dict()));red=a.bound(L//(p**power));assert a.pmul(p**power,red)==L;a.unit(p**power);records.append({'source_index':idx,'actual_scaled_M2_leading_image_text':str(actual_image),'actual_non_h_unit_multiplier_text':str(U),'actual_scaled_h2_leading_text':str(L),'actual_p_unit_power_removed':power,'actual_parameter_leading_text':str(red)})
 out={'all_five_leading_zero_conditions_equivalent_under_physical_unit_coordinate_change':True,'records':records,'scope':'m=p*h,c=p*s,pASunit;removedworkingunitUcontainsnoh. p2*oldLC_m(c=p*s)=U*newLC_h,soallclosedcommonleadingzeroandnonzeropatchesagree. Finalpunitpowerremovalretainszeroequivalence.'};return finish(out,a,st)
