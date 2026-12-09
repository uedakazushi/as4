"""All-closed C=u,Z=0: fresh actual norm/P, M coordinate, rank-four algebra and k^36 P identity."""
import json,time,signal,resource
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_C_equals_u_Z_zero_four_coefficient_positive_k36_P_weights.json.gz'

def parameter_norm_minors(module):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,K,J,H,L]
 q=module;D=a.decode(q['actual_essential_discriminant']);gen=[[a.decode(v)for v in row]for row in q['actual_module_generators']];owners=q['actual_generator_owners'];assert len(gen)==32 and all(v['phase_power']==i%2 for i,v in enumerate(owners));rows=gen[::2];base=rows[1]
 def primitive(v):
  p,d=v;a.unit(d);unit=a.o
  if p:
   for f in a.units:
    while not p.is_constant()and not p%f:p=p//f;unit=a.pmul(unit,f)
  scale=a.norm(d,unit);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(p);return a.bound(p),scale
 norm=a.sub(a.mul(base[0],base[0]),a.mul(D,a.mul(base[1],base[1])));N,ns=primitive(norm);assert len(N.to_dict())==189 and list(N.degrees())==[3,6,12]
 sources=[N];scales=[ns];raw=[norm]
 for i,row in enumerate(rows):
  v=a.sub(a.mul(base[1],row[0]),a.mul(base[0],row[1]));p,s=primitive(v);sources.append(p);scales.append(s);raw.append(v)
 P=list(map(a.decode,q['actual_P_target']));target,ts=primitive(a.sub(a.mul(base[1],P[0]),a.mul(base[0],P[1])))
 out={'status':'ACTUAL_PARAMETER_ONLY_NORM_AND_SIXTEEN_MINOR_NECESSITIES_WITHOUT_NEW_INVERSES','base_module_generator_index':2,'base_linear_source_owner':owners[2],'actual_base_linear_coefficients':list(map(a.encode,base)),'actual_parameter_necessary_source_texts':list(map(str,sources)),'actual_raw_parameter_necessities':list(map(a.encode,raw)),'actual_parameter_necessity_unit_scales':list(map(a.encode,scales)),'actual_P_elimination_target_text':str(target),'actual_P_elimination_unit_scale':a.encode(ts),'norm_degree':[3,6,12],'norm_terms':189,'all_normalization_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600
 return finish(out,a,st)

def M_source(norm):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','r','k'));m,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;old=fmpq_mpoly_ctx.get(('n','r','k'));x=norm;texts=x['actual_parameter_necessary_source_texts']+[x['actual_P_elimination_target_text']];t=k*k+1;A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;V=A*r-B;num=m+2*(r-1)-3*r*t;nimage=a.norm(num,t);K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;Lnum=r*num+t*(r*r-r+1);rawunits=[m,num,num-t,num+t,num-3*t,r,r-1,r+1,k,k-1,k+1,t,k*k-2*k-1,k*k+2*k-1,k**3-k*k+3*k-1,V,K,J,H,Lnum];units=[];factors=[]
 for q in rawunits:
  scalar,ff=q.factor();back=a.C.constant(scalar)
  for f,e in ff:
   for j in range(e):back=a.pmul(back,f)
   f=f/f.leading_coefficient()
   if f not in units:units.append(f)
  assert back==q;factors.append({'actual_unit_text':str(q),'factors':[(str(f),int(e))for f,e in ff]})
 a.units=units;records=[];mapped=[]
 for idx,text in enumerate(texts):
  p=fmpq_mpoly(text,old)
  if not p:mapped.append('0');records.append({'source_index':idx,'actual_normalized_source_text':'0'});continue
  deg=int(p.degrees()[0]);co=[a.poly(a.bound(a.C.from_dict({(0,mo[1],mo[2]):q for mo,q in p.to_dict().items()if mo[0]==j})))for j in range(deg+1)];v=co[-1]
  for j in range(deg-1,-1,-1):v=a.add(a.mul(v,nimage),co[j])
  a.unit(v[1]);poly=v[0];removed=a.o
  for u in units:
   while poly and not poly.is_constant()and not poly%u:poly=poly//u;removed=a.pmul(removed,u)
  scale=a.norm(v[1],removed);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(poly);mapped.append(str(poly));records.append({'source_index':idx,'actual_old_source_text':text,'actual_M_coordinate_value':a.encode(v),'actual_workingunit_scale':a.encode(scale),'actual_normalized_source_text':str(poly)});print('CU_M_UNIT_PARAMETER_SOURCE',idx,poly.degrees(),len(poly.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 assert a.sub(a.mul(a.poly(t),a.add(nimage,a.poly(3*r))),a.poly(2*(r-1)))==a.poly(m);Q=fmpq_mpoly(mapped[0],a.C);bar=a.C.from_dict({mo:q for mo,q in Q.to_dict().items()if mo[0]==0});print('CU_M_UNIT_NORM_ZERO_SECTION',bar.degrees(),len(bar.to_dict()),'factors',[(str(f)if len(f.to_dict())<15 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in bar.factor()[1]],flush=True)
 try:a.unit(bar);barunit=True
 except AssertionError:barunit=False
 beta=norm['actual_base_linear_coefficients'][1];assert not beta['imag'] and beta['den']==[[[0,0,0],'1']];bd={tuple(mo):fmpq(v)for mo,v in beta['real']};b0=a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in bd.items()if mo[0]==0});b1=a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in bd.items()if mo[0]==1});assert all(mo[0]<=1 for mo in bd);betaimage=a.add(a.poly(b0),a.mul(a.poly(b1),nimage));assert betaimage==a.poly(fmpq(-1,2)*r*m);a.unit(betaimage[0]);a.unit(betaimage[1]);out={'all_actual_M_coordinate_and_Q_P_unit_multiplybacks_exact':True,'all_actual_z_linear_coefficient_M_unit_coefficients_exact':True,'actual_n_image':a.encode(nimage),'source_texts':mapped[:-1],'actual_P_unit_target_text':mapped[-1],'actual_norm_zero_section_text':str(bar),'norm_zero_section_is_declared_workingunit':barunit,'working_units_factorizations':factors,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def Z_source(Msource):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','r','k'));m,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=Msource;Z=2*r*r*k*k+r*(k*k+3)-k*k-1;lc=2*k*k;units=[]
 for rec in x['working_units_factorizations']:
  for text,e in rec['factors']:
   f=fmpq_mpoly(text,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 a.units=units;records=[];mapped=[];error=None;status='RUNNING';current=None

 def co(poly,j):return a.C.from_dict({(mo[0],0,mo[2]):q for mo,q in poly.to_dict().items()if mo[1]==j})
 try:
  for idx,text in enumerate(x['source_texts']+[x['actual_P_unit_target_text']]):
   current=idx;p=a.bound(fmpq_mpoly(text,a.C))
   if not p:mapped.append('0');records.append({'source_index':idx,'actual_Z_quotient':a.encode(a.Z),'actual_remainder_text':'0'});continue
   v=a.poly(p);quot=a.Z
   while v[0]and v[0].degrees()[1]>=2:
    d=int(v[0].degrees()[1]);w=a.mul(a.norm(co(v[0],d),a.pmul(v[1],lc)),a.poly(r**(d-2)));quot=a.add(quot,w);v=a.sub(v,a.mul(w,a.poly(Z)))
   assert a.add(v,a.mul(quot,a.poly(Z)))==a.poly(p);assert all(not mo[0]and not mo[1]for mo in v[1].to_dict());a.unit(v[1]);poly=v[0];unit=a.o
   for f in units:
    while poly and not poly.is_constant()and not poly%f:poly=poly//f;unit=a.pmul(unit,f)
   a.unit(unit);assert a.pmul(poly,unit)==v[0];scale=a.norm(v[1],unit);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(poly);mapped.append(str(poly));records.append({'source_index':idx,'actual_old_mapped_source_text':text,'actual_Z_quotient':a.encode(quot),'actual_Z_remainder_fraction':a.encode(v),'actual_unit_scale':a.encode(scale),'actual_remainder_text':str(poly)});print('CU_Z0_M_SOURCE',idx,poly.degrees(),len(poly.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  status='ALL_CU_Z_ZERO_M_UNIT_SOURCE_COEFFICIENTS_EXACT'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE_NOT_FULL_SOURCE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_Z_polynomial_text':str(Z),'source_texts':mapped[:-1]if status=='ALL_CU_Z_ZERO_M_UNIT_SOURCE_COEFFICIENTS_EXACT'else mapped,'actual_P_unit_target_text':mapped[-1]if status=='ALL_CU_Z_ZERO_M_UNIT_SOURCE_COEFFICIENTS_EXACT'else None,'working_unit_texts':list(map(str,units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 assert out['status']=='ALL_CU_Z_ZERO_M_UNIT_SOURCE_COEFFICIENTS_EXACT',out['error']
 return finish(out,a,st)

def four_module(Zsource,Msource):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','r','k'));m,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;z=Zsource;pre=Msource;assert z['status']=='ALL_CU_Z_ZERO_M_UNIT_SOURCE_COEFFICIENTS_EXACT';Z=fmpq_mpoly(z['actual_Z_polynomial_text'],a.C);a.units=[fmpq_mpoly(t,a.C)for t in z['working_unit_texts']];Q=fmpq_mpoly(z['source_texts'][0],a.C);old=fmpq_mpoly(pre['source_texts'][0],a.C)
 def co(poly,slot,j):return a.C.from_dict({tuple(0 if q==slot else mo[q]for q in range(3)):v for mo,v in poly.to_dict().items()if mo[slot]==j})
 lc=co(Q,0,2);lcPre=co(old,0,3);a.unit(lcPre);sm=a.mul(a.decode(z['records'][0]['actual_unit_scale']),a.poly(m));assert all(not mo[0]for p in sm for mo in p.to_dict());a.unit(sm[0]);a.unit(sm[1]);delta=a.sub(a.mul(a.poly(lcPre),sm),a.poly(lc));quo,rem=divmod(delta[0],Z);assert not rem and a.pmul(quo,Z)==delta[0]
 # All factors of this LC are units at every AS point on Z=0 by the preceding congruence.
 sc,ff=lc.factor();back=a.C.constant(sc)
 for f,e in ff:
  for j in range(e):back=a.pmul(back,f)
  f=f/f.leading_coefficient()
  if f not in a.units:a.units.append(f)
 assert back==lc;H=a.norm(Q,lc);assert a.norm(co(H[0],0,2),H[1])==a.O;records=[];status='RUNNING';error=None;current=None

 def normal(v,ops):
  for idx,u in enumerate(a.units):
   while v[0]and not v[0].is_constant()and not v[0]%u:
    qq=v[0]//u;assert a.pmul(qq,u)==v[0];v=a.norm(qq,v[1]);ops.append({'op':'divide_workingunit','unit_index':idx,'actual_new_fraction':a.encode(v)})
  return v

 def reduce_poly(p,owner,kind):
  v=a.poly(a.bound(p));operations=[];qm=a.Z
  while v[0]and v[0].degrees()[0]>=2:
   if operations:v=normal(v,operations)
   if v[0].degrees()[0]<2:break
   d=int(v[0].degrees()[0]);w=a.mul(a.norm(co(v[0],0,d),v[1]),a.poly(m**(d-2)));oldv=v;v=a.sub(v,a.mul(w,H));assert a.add(v,a.mul(w,H))==oldv;operations.append({'op':'minus_monic_M2_necessary','weight':a.encode(w),'actual_new_fraction':a.encode(v)})
  oldv=v;rn=a.poly(v[0]);qr=a.Z
  while rn[0]and rn[0].degrees()[1]>=2:
   d=int(rn[0].degrees()[1]);w=a.mul(a.norm(co(rn[0],1,d),a.pmul(rn[1],2*k*k)),a.poly(r**(d-2)));qr=a.add(qr,w);rn=a.sub(rn,a.mul(w,a.poly(Z)))
  assert a.add(rn,a.mul(qr,a.poly(Z)))==a.poly(oldv[0]);v=a.norm(rn[0],a.pmul(rn[1],oldv[1]));operations.append({'op':'reduce_numerator_mod_Z_quadratic','actual_old_fraction':a.encode(oldv),'actual_Z_quotient':a.encode(qr),'actual_reduced_fraction':a.encode(v)});v=normal(v,operations);a.unit(v[1]);assert v[0].degrees()[0]<=1 and v[0].degrees()[1]<=1
  rec={'owner':owner,'kind':kind,'actual_source_text':str(p),'operations':operations,'actual_reduced_fraction':a.encode(v),'actual_coefficient_vector':[]}
  for i,j in[(0,0),(0,1),(1,0),(1,1)]:rec['actual_coefficient_vector'].append(str(a.C.from_dict({(0,0,mo[2]):q for mo,q in v[0].to_dict().items()if mo[0]==i and mo[1]==j})))
  records.append(rec);print('CU_Z0_FOUR_COEFFICIENT_VECTOR',owner,kind,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True);return v[0]
 try:
  for idx in[13,12,8,11]:
   current=idx;poly=reduce_poly(fmpq_mpoly(z['source_texts'][idx],a.C),{'source_index':idx},'ASnecessity')
   for mv,rv in[(1,0),(0,1),(1,1)]:reduce_poly(a.pmul(poly,m**mv*r**rv),{'source_index':idx,'from_reduced_vector':True,'M_power':mv,'r_power':rv},'ASnecessity')
  current='P';reduce_poly(fmpq_mpoly(z['actual_P_unit_target_text'],a.C),{'actual_P_target':True},'ASunit_target');status='ALL_CU_Z0_FOUR_COEFFICIENT_VECTORS_EXACT'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE_NOT_FULL_PROOF';error={'owner':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_monic_M2':a.encode(H),'actual_derived_LC_workingunit_text':str(lc),'actual_LC_preZ_workingunit_text':str(lcPre),'actual_LC_scale_times_M':a.encode(sm),'actual_LC_Z_congruence_quotient_text':str(quo),'working_unit_texts':list(map(str,a.units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 assert out['status']=='ALL_CU_Z0_FOUR_COEFFICIENT_VECTORS_EXACT',out['error']
 return finish(out,a,st)

def positive(fresh,fixed):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','r','k'));m,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=fresh;weights=fixed['weights'];assert len(weights)==16;g=k**fixed['k_power'];assert g==k**36;source=[a.decode(rec['actual_reduced_fraction'])[0]for rec in x['records'][:-1]];T=a.decode(x['records'][-1]['actual_reduced_fraction'])[0];s=a.z;records=[]
 for idx,(p,text)in enumerate(zip(source,weights)):
  w=a.bound(fmpq_mpoly(text,a.C));assert all(not mo[0]and not mo[1]for mo in w.to_dict());product=a.pmul(p,w);s=a.bound(s+product);records.append({'source_index':idx,'actual_weight_text':text})
 target=a.pmul(g,T);assert s==target;out={'all_full_char_zero_positive_P_coefficients_exact':True,'actual_k_unit_power':36,'actual_polynomial_target_text':str(T),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 assert [r['owner']for r in fresh['records'][:-1]]==fixed['source_owners']
 return finish(out,a,st)
