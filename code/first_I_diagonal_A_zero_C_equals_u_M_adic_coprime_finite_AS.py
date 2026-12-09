"""C=u,VZ-unit: global M-adic quadratic sources and two coprime plane minors."""
import json,time,signal,resource,itertools
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def M_adic_sources(freshM):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','r','k'));m,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=freshM;units=[]
 for rec in x['working_units_factorizations']:
  for text,e in rec['factors']:
   f=fmpq_mpoly(text,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 Z=2*r*r*k*k+r*(k*k+3)-k*k-1;units.append(Z);a.units=units;base=fmpq_mpoly(x['source_texts'][0],a.C)
 def co(poly,j):return a.C.from_dict({(0,mo[1],mo[2]):q for mo,q in poly.to_dict().items()if mo[0]==j})
 barbase=a.bound(co(base,0));a.unit(barbase);records=[];status='RUNNING';error=None;current=None

 def normal(v,ops):
  for idx,u in enumerate(units):
   while v[0]and not v[0].is_constant()and not v[0]%u:
    q=v[0]//u;assert a.pmul(q,u)==v[0];old=v;v=a.norm(q,v[1]);ops.append({'op':'divide_workingunit','unit_index':idx,'actual_old_fraction':a.encode(old),'actual_new_fraction':a.encode(v)})
  return v
 try:
  texts=x['source_texts']+[x['actual_P_unit_target_text']]
  for idx in[13,17,12,8,11,3,4,5,6,7,9,10,14,15,16]:
   current=idx;p=a.bound(fmpq_mpoly(texts[idx],a.C));v=a.poly(p);ops=[]
   for iteration in range(8):
    if not v[0]or v[0].degrees()[0]<3:break
    before=v;rho=a.norm(co(v[0],0),a.pmul(v[1],barbase));a.unit(rho[1]);assert all(not mo[0]for q in rho for mo in q.to_dict());W=a.sub(v,a.mul(rho,a.poly(base)));q,rem=divmod(W[0],m);assert not rem and a.pmul(q,m)==W[0];v=a.norm(q,W[1]);assert a.add(a.mul(a.poly(m),v),a.mul(rho,a.poly(base)))==before;ops.append({'op':'positive_M0_subtraction_and_M_unit_division','actual_old_fraction':a.encode(before),'actual_Q0_weight':a.encode(rho),'actual_before_unit_normalization':a.encode(v)});v=normal(v,ops);print('CU_VZ_M_ADIC_STEP',idx,iteration,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
   assert v[0].degrees()[0]<=2;a.unit(v[1]);records.append({'source_index':idx,'kind':'ASunit_target'if idx==17 else'ASnecessity','actual_old_text':str(p),'operations':ops,'actual_M_quadratic_fraction':a.encode(v)});print('CU_VZ_M_ADIC_ROW',idx,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),flush=True)
  status='ALL_CU_VZ_UNIT_M_ADIC_PARAMETER_SOURCES_EXACT'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE_NOT_FULL_PROOF';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_Q0_reference_text':str(base),'actual_M0_workingunit_text':str(barbase),'working_unit_texts':list(map(str,units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 assert out['status']=='ALL_CU_VZ_UNIT_M_ADIC_PARAMETER_SOURCES_EXACT',out['error']
 return finish(out,a,st)

def two_coprime_minors_and_reference_monic_cubic(fresh):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','r','k'));m,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;a.units=[fmpq_mpoly(t,a.C)for t in fresh['working_unit_texts']];records={q['source_index']:q for q in fresh['records']};indices=[13,12,8,11];rows=[]
 for idx in indices:
  p,d=a.decode(records[idx]['actual_M_quadratic_fraction']);assert p.degrees()[0]<=2;a.unit(d);rows.append([a.bound(a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in p.to_dict().items()if mo[0]==j}))for j in range(3)])
 dets=[];detrecords=[]
 for inds in[(0,1,2),(0,1,3)]:
  value=a.z
  for perm in itertools.permutations(range(3)):
   sign=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));p=a.C.constant(sign)
   for q,j in enumerate(perm):p=a.pmul(p,rows[inds[q]][j])
   value=a.bound(value+p)
  raw=value;unit=a.o
  for f in a.units:
   while value and not value.is_constant()and not value%f:value=value//f;unit=a.pmul(unit,f)
  assert a.pmul(unit,value)==raw;a.unit(unit);assert not value.degrees()[0];totaldegree=int(max(sum(mo)for mo in value.to_dict()));dets.append(value);detrecords.append({'actual_source_indices':[indices[i]for i in inds],'actual_coefficient_matrix_texts':[[str(p)for p in rows[i]]for i in inds],'actual_raw_determinant_text':str(raw),'actual_AS_unit_removed_text':str(unit),'actual_primitive_necessary_parameter_polynomial_text':str(value),'actual_total_degree':totaldegree});print('CU_ALL_CLOSED_TWO_PARAMETER_MINOR',inds,value.degrees(),len(value.to_dict()),totaldegree,flush=True)
 gcd=dets[0].gcd(dets[1]);assert gcd==a.o;degrees=[r['actual_total_degree']for r in detrecords];assert degrees==[43,60];pointbound=degrees[0]*degrees[1];assert pointbound==2580
 Q=a.bound(fmpq_mpoly(fresh['actual_Q0_reference_text'],a.C));assert Q.degrees()[0]==3
 def co(j):return a.bound(a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in Q.to_dict().items()if mo[0]==j}))
 lc=co(3);a.unit(lc);monic=[a.norm(co(j),lc)for j in range(4)];assert monic[3]==a.O;assert a.total(a.mul(v,a.poly(m**j))for j,v in enumerate(monic))==a.norm(Q,lc)
 for num,den in monic:a.unit(den)
 candidatebound=6*pointbound;assert candidatebound==15480
 out={'all_two_minors_unit_contents_and_reference_monic_cubic_coefficients_exact':True,'records':detrecords,'actual_two_parameter_polynomial_gcd_text':str(gcd),'all_closed_parameter_pair_bound':pointbound,'actual_reference_M3_leading_unit_text':str(lc),'actual_reference_monic_M3_coefficients':list(map(a.encode,monic)),'all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign':candidatebound,'scope':'EntireC=uASafterretainedV0empty191/Z0empty202,allclosedphysicalcoefficients. CoprimeplaneparameterpolynomialsQQ[r,k]totaldegrees43/60=>finite<=2580pairsbyBezoutunderchar0algclosedextension;globalactualmonicM3<=3Mroots/uniquenormalizedphase/2uroots=>15480physicalcandidatesperNaksign,notisoclasses/ASexistence.'}
 return finish(out,a,st)
