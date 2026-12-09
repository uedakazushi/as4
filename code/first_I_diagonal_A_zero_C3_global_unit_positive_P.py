"""Entire A0: exclude all three roots of k^3-k^2+3k-1 using actual open/Z0 P identities."""
import json,time,signal,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
from first_I_diagonal_A_zero_open_M_adic_quadratic_finite_leading_boundary import scaled_sources as unit_scale_sources
INPUT='research_inputs/first_I_diagonal_A_zero_C3_all_closed_open_and_Z_zero_positive_P_weights.json.gz'

def true_M_actions(previous206):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','p','c','k'));m,p,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;x=previous206;S=x['fresh_all_actual_H3_and_14_small_necessities_P_in_M_p_c_units'];M=x['fresh_global_positive_M0_adic_quadratic_11_necessities_and_actual_P'];units=[]
 for rec in S['working_units_factorizations']:
  for text,e in rec['factors']:
   f=fmpq_mpoly(text,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 a.units=units;Q=fmpq_mpoly(S['source_texts'][0],a.C);co=lambda P,j:a.C.from_dict({(0,mo[1],mo[2],mo[3]):v for mo,v in P.to_dict().items()if mo[0]==j});lc=co(Q,3);a.unit(lc);H=a.norm(Q,lc);records=[];byidx={r['source_index']:r for r in M['records']};status='RUNNING';error=None;current=None

 def add(P,owner,kind):
  v=a.poly(P);ops=[]
  while v[0]and v[0].degrees()[0]>=3:
   d=int(v[0].degrees()[0]);w=a.mul(a.norm(co(v[0],d),v[1]),a.poly(m**(d-3)));old=v;v=a.sub(v,a.mul(w,H));assert a.add(v,a.mul(w,H))==old;ops.append({'op':'minus_monic_actual_H3','actual_weight':a.encode(w),'actual_new_fraction':a.encode(v)})
  a.unit(v[1]);U=a.o;old=v
  for f in units:
   while v[0]and not v[0].is_constant()and not v[0]%f:v=a.norm(v[0]//f,v[1]);U=a.pmul(U,f)
  assert a.mul(v,a.poly(U))==old;a.unit(U);assert v[0].degrees()[0]<=2;records.append({'owner':owner,'kind':kind,'actual_old_polynomial_text':str(P),'operations':ops,'actual_AS_unit_removed_text':str(U),'actual_reduced_fraction':a.encode(v),'actual_coefficient_vector_texts':[str(co(v[0],j))for j in range(3)]});print('PROPER_OPEN_TRUE_M_ACTION_VECTOR',owner,kind,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True);return v[0]
 try:
  for idx in [1,11,2,5,6]:
   current=idx;P,D=a.decode(byidx[idx]['actual_M_quadratic_fraction']);a.unit(D);P=add(P,{'source_index':idx,'M_power':0},'ASnecessity')
   for power in [1,2]:P=add(a.pmul(P,m),{'source_index':idx,'M_power':power,'from_previous_reduced_necessary_numerator':True},'ASnecessity')
  P,D=a.decode(byidx[15]['actual_M_quadratic_fraction']);a.unit(D);add(P,{'source_index':15,'M_power':0},'ASunit_target');status='ALL_PROPER_OPEN_TRUE_M_ACTION_FIFTEEN_VECTORS_AND_ACTUAL_P_NATIVE_PASS'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'records':records,'working_unit_texts':list(map(str,units)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_OPEN_TRUE_M_ACTION_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']
 return finish(out,a,st)

def true_ell_actions(ellfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;old=fmpq_mpoly_ctx.get(('ell','p','k'));x=ellfresh
 def image(text):
  P=fmpq_mpoly(text,old);return a.bound(a.C.from_dict({(mo[0],mo[1],0,mo[2]):v for mo,v in P.to_dict().items()}))
 def decode(encoded):
  assert not encoded['imag'];N=a.C.from_dict({(mo[0],mo[1],0,mo[2]):fmpq(v)for mo,v in encoded['real']});D=a.C.from_dict({(mo[0],mo[1],0,mo[2]):fmpq(v)for mo,v in encoded['den']});return a.norm(N,D)
 a.units=[image(t)for t in x['working_unit_texts']];A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;D=(k*k+1)*(1-p)-2*p*p*k*k;VZ=2*A*p*p-B*D
 for f,e in VZ.factor()[1]:
  f=f/f.leading_coefficient()
  if f not in a.units:a.units.append(f)
 Q=image(x['actual_reference_Q0_text']);co=lambda P,j:a.C.from_dict({(0,mo[1],0,mo[3]):v for mo,v in P.to_dict().items()if mo[0]==j});lc=co(Q,2);a.unit(lc);H=a.norm(Q,lc);byidx={r['source_index']:r for r in x['records']};records=[];actual=[];status='RUNNING';error=None;current=None

 def add(P,owner,kind):
  v=a.poly(P);ops=[]
  while v[0]and v[0].degrees()[0]>=2:
   deg=int(v[0].degrees()[0]);w=a.mul(a.norm(co(v[0],deg),v[1]),a.poly(h**(deg-2)));oldv=v;v=a.sub(v,a.mul(w,H));assert a.add(v,a.mul(w,H))==oldv;ops.append({'actual_reference_ell2_weight':a.encode(w),'actual_new_fraction':a.encode(v)})
  a.unit(v[1]);unit=a.o;oldv=v
  for f in a.units:
   while v[0]and not v[0].is_constant()and not v[0]%f:v=a.norm(v[0]//f,v[1]);unit=a.pmul(unit,f)
  assert a.mul(v,a.poly(unit))==oldv;a.unit(unit);assert v[0].degrees()[0]<=1;records.append({'source_index':len(records),'actual_scaled_source_text':str(v[0])});actual.append({'owner':owner,'kind':kind,'actual_old_polynomial_text':str(P),'operations':ops,'actual_removed_unit_text':str(unit),'actual_reduced_fraction':a.encode(v)});print('PROPER_Z0_TRUE_ELL_ACTION',owner,kind,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True);return v[0]
 try:
  for idx in [1,11,2,5,6]:
   current=idx;P,dd=decode(byidx[idx]['actual_ell_linear_fraction']);a.unit(dd);P=add(P,{'source_index':idx,'ell_power':0},'ASnecessity');add(a.pmul(P,h),{'source_index':idx,'ell_power':1,'from_reduced_previous_necessary':True},'ASnecessity')
  P,dd=decode(byidx[15]['actual_ell_linear_fraction']);a.unit(dd);add(P,{'source_index':15,'ell_power':0},'ASunit_target');status='ALL_PROPER_Z0_V_UNIT_TRUE_ELL_ACTION_MODULE_NATIVE_PASS'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'records':records,'actual_module_records':actual,'working_unit_texts':list(map(str,a.units)),'scope':'hHEREell=pN-p+1,NOTopenm/p;properZ0Vunit,204WASunitneeded. NoCuκgateused.','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_Z0_TRUE_ELL_MODULE_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']
 return finish(out,a,st)

def scale_M_actions(fresh,Sfresh):
 fake={'working_unit_texts':fresh['working_unit_texts'],'records':[{'source_index':i,'actual_M_quadratic_fraction':r['actual_reduced_fraction']}for i,r in enumerate(fresh['records'])]};return unit_scale_sources(fake,Sfresh)

def closed_field_source(fresh,case):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;x=fresh;q=k*k+2*k-1 if case=='qplus'else k**3-k*k+3*k-1;degree=int(q.degrees()[3]);assert q.factor()[1]==[(q,1)];qu=fmpq_poly([q.to_dict().get((0,0,0,j),0)for j in range(degree+1)])
 def reduce(P):
  Q,R=divmod(a.bound(P),q);assert a.bound(a.pmul(Q,q)+R)==P;return a.bound(R)
 def mul(P,Q):return reduce(a.pmul(P,Q))
 def inv(P):
  assert P and all(not any(mo[:3])for mo in P.to_dict());pu=fmpq_poly([P.to_dict().get((0,0,0,j),0)for j in range(int(P.degrees()[3])+1)]);g,u,v=pu.xgcd(qu);assert g==1;im=a.C.from_dict({(0,0,0,j):c for j,c in enumerate(u.coeffs())});assert mul(P,im)==a.o;return im
 unitimages=[]
 for text in x['working_unit_texts']:
  P=fmpq_mpoly(text,a.C);image=reduce(P);assert image;unitimages.append(image)
 records=[]
 for rec in x['records']:
  idx=rec['source_index'];P=fmpq_mpoly(rec['actual_scaled_source_text'],a.C);image=reduce(P);v=image;U=a.o;divisions=[]
  if v:
   for j,f in enumerate(unitimages):
    if f.is_constant()or all(not any(mo[:3])for mo in f.to_dict()):continue
    while v and not v.is_constant()and not v%f:
     quotient=v//f;assert a.pmul(quotient,f)==v;v=quotient;U=mul(U,f);divisions.append(j)
   lead=max((mo[:3]for mo in v.to_dict()));c=a.C.from_dict({(0,0,0,mo[3]):c for mo,c in v.to_dict().items()if mo[:3]==lead});ci=inv(c);normal=mul(v,ci);assert mul(normal,c)==v;assert mul(mul(normal,c),U)==image
  else:c=a.o;ci=a.o;normal=a.z
  records.append({'source_index':idx,'actual_old_polynomial_text':str(P),'actual_closed_field_image_text':str(image),'actual_removed_known_workingunit_image_indices':divisions,'actual_removed_workingunit_product_text':str(U),'actual_coefficient_field_unit_text':str(c),'actual_coefficient_field_unit_inverse_text':str(ci),'actual_normalized_closed_field_source_text':str(normal)});print('CLOSED_SPECTRAL_M_MODULE_SOURCE',case,idx,normal.degrees(),len(normal.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 assert records[-1]['source_index']==len(records)-1;out={'status':'ALL_CLOSED_SPECTRAL_TRUE_M_ACTION_MODULE_SOURCE_NATIVE_PASS','case':case,'actual_irreducible_spectral_minimal_polynomial_text':str(q),'closed_field_degree':degree,'actual_working_unit_images':list(map(str,unitimages)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('CLOSED_SPECTRAL_MODULE_SOURCE_NATIVE_PASS',case,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def positive(fresh,fixed,old_working_unit_texts,target_kind):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;q=k**3-k*k+3*k-1;assert fresh['case']=='C3'and fresh['actual_irreducible_spectral_minimal_polynomial_text']==str(q);a.units=[fmpq_mpoly(t,a.C)for t in old_working_unit_texts];weights=fixed['weights'];assert len(weights)==len(fresh['records'])-1;T=a.bound(fmpq_mpoly(fresh['records'][-1]['actual_normalized_closed_field_source_text'],a.C));A=(k*k-1)*q;B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;D=p*s*(k-s*(k*k+k+1))*(A-B*s)*(2*p*p*(k*k+s)+(p-1)*(k*k+1))if target_kind=='open_KVZ'else a.o;assert target_kind in ['open_KVZ','Z_zero_one'];a.unit(D);total=a.z;records=[]
 for rec,wt in zip(fresh['records'][:-1],weights):
  P=a.bound(fmpq_mpoly(rec['actual_normalized_closed_field_source_text'],a.C));w=a.bound(fmpq_mpoly(wt,a.C));assert not w or all(not mo[0]and mo[3]<3 for mo in w.to_dict());total=a.bound(total+a.pmul(P,w));records.append({'source_index':rec['source_index'],'actual_weight_text':wt})
 target=a.pmul(D,T);difference=a.bound(total-target);quo,rem=divmod(difference,q);assert not rem and a.pmul(quo,q)==difference;out={'all_full_char_zero_actual_P_positive_identity_mod_C3_exact':True,'target_kind':target_kind,'actual_P_unit_target_text':str(T),'actual_old_workingunit_target_multiplier_text':str(D),'actual_C3_quotient_text':str(quo),'records':records,'scope':'FULLQQ[h,p,s,k]sumwiVi-D*T=C3*quotientallcoeffs;DolddeclaredASunit/openKVZorZ0one. Noκdenominator/onlyQQnumericconstantsinweights,ALLthreeconjugates.'};print('ALL_CLOSED_C3_FULL_POLYNOMIAL_POSITIVE_ACTUAL_P_PASS',target_kind,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True);return finish(out,a,st)

def V_zero_empty_on_C3():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('r','k'));r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*2;q=k**3-k*k+3*k-1;A=(k*k-1)*q;B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;V=A*r-B;assert a.bound(V+B)==a.pmul(a.pmul(k*k-1,q),r);quo,b=divmod(B,q);assert a.bound(a.pmul(quo,q)+b)==B;qu=fmpq_poly([q.to_dict().get((0,j),0)for j in range(4)]);bu=fmpq_poly([b.to_dict().get((0,j),0)for j in range(3)]);g,u,v=bu.xgcd(qu);assert g==1;inv=a.C.from_dict({(0,j):c for j,c in enumerate(u.coeffs())});product=a.pmul(b,inv);dq,rem=divmod(product-a.o,q);assert not rem and a.pmul(dq,q)==product-a.o;out={'all_closed_C3_V_zero_physically_empty':True,'actual_A_text':str(A),'actual_B_text':str(B),'actual_V_plus_B_over_C3_text':str((k*k-1)*r),'actual_B_mod_C3_text':str(b),'actual_B_field_inverse_text':str(inv),'scope':'ForALLr,C,all3closedC3roots,A=0,Bunit,V=-Bunit. NoV0originalphysicalpoint;notanASsufficiencyclaim.'};return finish(out,a,st)
