"""All-closed A0: the entire VZ=0 AS boundary has at most 11460 candidates."""
import json,time,resource,signal
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def ell_adic_sources(ellfresh,boundaryfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=ellfresh;boundary=boundaryfresh;W=fmpq_mpoly(boundary['actual_W_text'],a.C);units=[]
 for rec in x['working_units_factorizations']:
  for s,e in rec['factors']:
   f=fmpq_mpoly(s,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 # W is an AS unit on proper Z0,V-unit by ready204, not on all proper A0.
 units.append(W);a.units=units;base=fmpq_mpoly(x['source_texts'][0],a.C);co=lambda poly,j:a.C.from_dict({(0,mo[1],mo[2]):q for mo,q in poly.to_dict().items()if mo[0]==j});bar=co(base,0);a.unit(bar);texts=x['source_texts']+[x['actual_P_unit_target_text']];records=[];status='RUNNING';error=None;current=None

 def normal(v,ops):
  for idx,f in enumerate(units):
   while v[0]and not v[0].is_constant()and not v[0]%f:
    q=v[0]//f;assert a.pmul(q,f)==v[0];old=v;v=a.norm(q,v[1]);ops.append({'op':'divide_workingunit','unit_index':idx,'actual_old_fraction':a.encode(old),'actual_new_fraction':a.encode(v)})
  return v
 try:
  for idx in [1,15,11,2,5,6,7,8,9,12,13,14]:
   current=idx;P=a.bound(fmpq_mpoly(texts[idx],a.C));v=a.poly(P);ops=[]
   for iteration in range(8):
    if not v[0]or v[0].degrees()[0]<2:break
    old=v;rho=a.norm(co(v[0],0),a.pmul(v[1],bar));a.unit(rho[1]);assert all(not mo[0]for f in rho for mo in f.to_dict());R=a.sub(v,a.mul(rho,a.poly(base)));q,rem=divmod(R[0],ell);assert not rem and a.pmul(q,ell)==R[0];v=a.norm(q,R[1]);assert a.add(a.mul(a.poly(ell),v),a.mul(rho,a.poly(base)))==old;ops.append({'op':'positive_ell0_Q0_subtraction_and_ell_unit_division','actual_old_fraction':a.encode(old),'actual_Q0_weight':a.encode(rho),'actual_before_normalization':a.encode(v)});v=normal(v,ops)
   assert v[0].degrees()[0]<=1;a.unit(v[1]);records.append({'source_index':idx,'actual_ell_linear_fraction':a.encode(v),'operations':ops});print('PROPER_Z_VW_ELL_ADIC_ROW',idx,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  status='ALL_PROPER_Z_VW_UNIT_ELL_ADIC_LINEAR_SOURCES_NATIVE_PASS'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_reference_Q0_text':str(base),'actual_ell0_workingunit_text':str(bar),'working_unit_texts':list(map(str,units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_Z_VW_ELL_ADIC_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']
 return finish(out,a,st)

def two_coprime_minors_and_monic_reference(fresh):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;a.units=[fmpq_mpoly(s,a.C)for s in fresh['working_unit_texts']];co=lambda P,j:a.bound(a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in P.to_dict().items()if mo[0]==j}));records_by_index={r['source_index']:r for r in fresh['records']};coeffs={}
 for idx in [1,11,2]:
  P,D=a.decode(records_by_index[idx]['actual_ell_linear_fraction']);a.unit(D);assert P.degrees()[0]<=1;coeffs[idx]=[co(P,0),co(P,1)]
 records=[];polys=[]
 for idx in [11,2]:
  raw=a.bound(a.pmul(coeffs[1][0],coeffs[idx][1])-a.pmul(coeffs[1][1],coeffs[idx][0]));P=raw;U=a.o
  for f in a.units:
   while P and not P.is_constant()and not P%f:P=P//f;U=a.pmul(U,f)
  assert a.pmul(P,U)==raw;a.unit(U);dg=int(max(sum(mo)for mo in P.to_dict()));polys.append(P);records.append({'actual_source_indices':[1,idx],'actual_coefficient_matrix_texts':[[str(f)for f in coeffs[j]]for j in [1,idx]],'actual_raw_determinant_text':str(raw),'actual_AS_unit_removed_text':str(U),'actual_primitive_parameter_necessity_text':str(P),'actual_total_degree':dg});print('PROPER_Z_VW_FINITE_ACTUAL_TWO_MINOR',idx,P.degrees(),len(P.to_dict()),dg,flush=True)
 gcd=polys[0].gcd(polys[1]);assert gcd==a.o;degrees=[r['actual_total_degree']for r in records];assert degrees==[49,56];pairs=degrees[0]*degrees[1];assert pairs==2744;Q=a.bound(fmpq_mpoly(fresh['actual_reference_Q0_text'],a.C));assert Q.degrees()[0]==2;lc=co(Q,2);t=k*k+1;D=t*(1-p)-2*p*p*k*k;A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;VZ=a.bound(2*A*p*p-B*D)
 # VZ is physical V times D, so its factors are AS units only on this V-unit patch.
 scalar,ff=VZ.factor();back=a.C.constant(scalar)
 for f,e in ff:
  for j in range(e):back=a.pmul(back,f)
  f=f/f.leading_coefficient()
  if f not in a.units:a.units.append(f)
 assert back==VZ;a.unit(lc);monic=[a.norm(co(Q,j),lc)for j in range(3)];assert monic[2]==a.O;assert a.total(a.mul(v,a.poly(ell**j))for j,v in enumerate(monic))==a.norm(Q,lc)
 for num,den in monic:a.unit(den)
 vunit_bound=4*pairs;assert vunit_bound==10976;all_boundary=vunit_bound+484;assert all_boundary==11460;out={'all_two_coprime_actual_minors_and_reference_monic_ell2_exact':True,'records':records,'actual_two_parameter_polynomial_gcd_text':str(gcd),'all_closed_proper_Z_zero_V_unit_parameter_pair_bound':pairs,'actual_reference_ell2_leading_AS_unit_text':str(lc),'actual_reference_monic_ell2_coefficients':list(map(a.encode,monic)),'all_closed_proper_Z_zero_V_unit_normalized_AS_candidate_bound_both_u_per_Nak_sign':vunit_bound,'all_closed_entire_A_zero_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign':all_boundary,'logical_glue':'W0properZ0VunitASempty204=>remainingVWunit;twoplanenecessities49/56gcd1=>2744pairs,referenceell2monic/phaseunique/2uroots=>10976. Retained201ALLA0V0finite484,C=uV0empty191/C=uZ0empty202/C0empty179=>ENTIREALLCclosedVZ0finite10976+484=11460perNaksign. NotASexistence/sufficiency/fullrecognition/isomorphism.'};return finish(out,a,st)
