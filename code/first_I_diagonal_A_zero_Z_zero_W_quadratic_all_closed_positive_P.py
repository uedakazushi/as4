"""Proper Z=0,V-unit: exclude the complete W(p,k)=0 curve by actual k^8 P."""
import json,time,resource,signal
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_Z_zero_W_quadratic_two_coefficient_positive_k8_P_weights.json.gz'

def ell_source(zfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;old=fmpq_mpoly_ctx.get(('N','p','k'));x=zfresh;Nimage=a.norm(ell+p-1,p);t=k*k+1;D=t*(1-p)-2*p*p*k*k;Knum=2*p*p*k-D*(k*k+k+1);nnum=ell-p*p+p-1;rawunits=[ell,p,p+1,D,D-2*p,2*p*p-D,2*p*p+D,k,k-1,k+1,t,k*k-2*k-1,Knum,nnum,nnum-p,nnum+p,nnum-3*p];units=[];factors=[]
 for raw in rawunits:
  scalar,ff=raw.factor();back=a.C.constant(scalar)
  for f,e in ff:
   for j in range(e):back=a.pmul(back,f)
   fm=f/f.leading_coefficient()
   if fm not in units:units.append(fm)
  assert back==raw;factors.append({'actual_unit_text':str(raw),'factors':[(str(f),int(e))for f,e in ff]})
 a.units=units;records=[];polys=[]
 for idx,text in enumerate(x['source_texts']+[x['actual_P_unit_target_text']]):
  poly=fmpq_mpoly(text,old)
  if not poly:polys.append('0');records.append({'source_index':idx,'actual_normalized_source_text':'0'});continue
  deg=int(poly.degrees()[0]);co=[a.poly(a.bound(a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in poly.to_dict().items()if mo[0]==j})))for j in range(deg+1)];v=co[-1]
  for j in range(deg-1,-1,-1):v=a.add(a.mul(v,Nimage),co[j])
  a.unit(v[1]);q=v[0];U=a.o
  for f in units:
   while q and not q.is_constant()and not q%f:q=q//f;U=a.pmul(U,f)
  scale=a.norm(v[1],U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(q);polys.append(str(q));records.append({'source_index':idx,'actual_old_source_text':text,'actual_ell_image':a.encode(v),'actual_unit_scale':a.encode(scale),'actual_normalized_source_text':str(q)});print('PROPER_Z0_ELL_SOURCE',idx,q.degrees(),len(q.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 Q0=fmpq_mpoly(polys[0],a.C);bar=a.C.from_dict({mo:q for mo,q in Q0.to_dict().items()if mo[0]==0});print('PROPER_Z0_ELL_ZERO_SECTION',bar.degrees(),len(bar.to_dict()),'factors',[(str(f)if len(f.to_dict())<18 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in bar.factor()[1]],flush=True)
 try:a.unit(bar);barunit=True
 except AssertionError:barunit=False
 out={'all_proper_Z0_ell_unit_source_coefficients_exact':True,'actual_N_image':a.encode(Nimage),'source_texts':polys[:-1],'actual_P_unit_target_text':polys[-1],'actual_reference_ell_zero_section_text':str(bar),'ell_zero_section_is_declared_workingunit':barunit,'working_units_factorizations':factors,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_PROPER_Z0_ELL_UNIT_ACTUAL_SOURCE',a.products,a.maxdegrees,a.maxbits,'barunit',barunit,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def quartic_source(ellfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=ellfresh;bar=fmpq_mpoly(x['actual_reference_ell_zero_section_text'],a.C);W=next(f for f,e in bar.factor()[1]if f.degrees()[1]==2 and f.degrees()[2]==4);co=lambda poly,j:a.C.from_dict({(0,0,mo[2]):q for mo,q in poly.to_dict().items()if mo[1]==j});lc=co(W,2);q=next(f for f,e in lc.factor()[1]if f.degrees()[2]==4);assert q.factor()[1]==[(q,1)];ku=fmpq_poly([0,1]);qu=fmpq_poly([q.to_dict().get((0,0,j),0)for j in range(5)]);B=co(W,1);C=co(W,0);bu=fmpq_poly([B.to_dict().get((0,0,j),0)for j in range(5)]);g,ss,tt=bu.xgcd(qu);assert g==1;Binv=a.C.from_dict({(0,0,j):v for j,v in enumerate(ss.coeffs())})
 def reduce(poly):
  quo,rem=divmod(a.bound(poly),q);assert a.bound(a.pmul(quo,q)+rem)==poly;return a.bound(rem)
 def mul(a0,b0):return reduce(a.pmul(a0,b0))
 pim=-mul(C,Binv);assert reduce(mul(B,pim)+C)==a.z;assert reduce(co(W,2))==a.z;A=(k*k-1)*(k**3-k*k+3*k-1);BB=k**6+k**5+4*k**4+4*k**3+3*k*k-k;t=k*k+1;D=reduce(t*(1-pim)-2*mul(pim,pim)*k*k);VZ=reduce(2*mul(A,mul(pim,pim))-mul(BB,D));pureunits=[pim,pim+1,D,D-2*pim,2*mul(pim,pim)-D,2*mul(pim,pim)+D,reduce(2*mul(pim,pim)*k-mul(D,k*k+k+1))];zero_units=[i for i,v in enumerate(pureunits)if not reduce(v)];print('PROPER_Z_W_QUARTIC_BOUNDARY','q',q,'p_image',pim,'VZ',VZ,'zero_physical_unit_indices',zero_units,flush=True);texts=x['source_texts']+[x['actual_P_unit_target_text']];images=[];records=[]
 for idx,text in enumerate(texts):
  P=fmpq_mpoly(text,a.C)
  if not P:images.append(a.z);records.append({'source_index':idx,'actual_image_text':'0'});continue
  deg=int(P.degrees()[1]);coeffs=[a.C.from_dict({(mo[0],0,mo[2]):v for mo,v in P.to_dict().items()if mo[1]==j})for j in range(deg+1)];v=reduce(coeffs[-1])
  for j in range(deg-1,-1,-1):v=reduce(mul(v,pim)+coeffs[j])
  power=0
  while v and not v%ell:
   oldv=v;v=v//ell;assert a.pmul(v,ell)==oldv;power+=1
  images.append(v);records.append({'source_index':idx,'actual_image_text':str(v),'removed_ell_AS_unit_power':power});print('PROPER_Z_W_QUARTIC_SOURCE',idx,v.degrees(),len(v.to_dict()),flush=True)
 status='PHYSICAL_UNIT_BOUNDARY_EMPTY'if zero_units else('V_UNIT_DOMAIN_EMPTY'if not VZ else'NEEDS_ELL_CHECK');out={'status':status,'actual_W_text':str(W),'actual_leading_quartic_text':str(q),'actual_p_image_text':str(pim),'actual_VZ_image_text':str(VZ),'zero_physical_units':zero_units,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_Z_W_QUARTIC_BOUNDARY_FINISH',status,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def quartic_finish(boundaryfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=boundaryfresh;q=fmpq_mpoly(x['actual_leading_quartic_text'],a.C)
 def reduce(poly):
  quo,rem=divmod(a.bound(poly),q);assert a.bound(a.pmul(quo,q)+rem)==poly;return a.bound(rem)
 def mul(x,y):return reduce(a.pmul(x,y))
 def inv(f):
  assert all(not mo[0]and not mo[1]for mo in f.to_dict());du=int(q.degrees()[2]);fu=fmpq_poly([f.to_dict().get((0,0,j),0)for j in range(max(0,int(f.degrees()[2]))+1)]);qu=fmpq_poly([q.to_dict().get((0,0,j),0)for j in range(du+1)]);g,s,t=fu.xgcd(qu);assert g==1;v=a.C.from_dict({(0,0,j):c for j,c in enumerate(s.coeffs())});assert mul(f,v)==a.o;return v
 base=fmpq_mpoly(x['records'][0]['actual_image_text'],a.C);assert base.degrees()[0]==1;co=lambda poly,j:a.C.from_dict({(0,0,mo[2]):v for mo,v in poly.to_dict().items()if mo[0]==j});lc=co(base,1);ci=inv(lc);im=-mul(co(base,0),ci);assert reduce(mul(lc,im)+co(base,0))==a.z;print('PROPER_W_QUARTIC_ELL_IMAGE',im,flush=True);records=[]
 for rec in x['records']:
  idx=rec['source_index'];P=fmpq_mpoly(rec['actual_image_text'],a.C)
  if not P:v=a.z
  else:
   degree=int(P.degrees()[0]);v=reduce(co(P,degree))
   for j in range(degree-1,-1,-1):v=reduce(mul(v,im)+co(P,j))
  records.append({'source_index':idx,'actual_full_parameter_residual_text':str(v)});print('PROPER_W_QUARTIC_FINAL',idx,v,flush=True)
 nonzero=[r for r in records if r['source_index']<15 and r['actual_full_parameter_residual_text']!='0'];pzero=records[-1]['actual_full_parameter_residual_text']=='0';assert nonzero or pzero
 if nonzero:invariant=fmpq_mpoly(nonzero[0]['actual_full_parameter_residual_text'],a.C);unitinv=inv(invariant);assert mul(invariant,unitinv)==a.o
 out={'status':'ALL_FOUR_J4_CLOSED_W_ZERO_ORIGINAL_AS_EXCLUDED','actual_ell_image_text':str(im),'actual_ell_linear_LC_text':str(lc),'actual_ell_linear_LC_inverse_text':str(ci),'all_full_parameter_residuals':records,'first_nonzero_necessary_residual_inverse_text':str(unitinv)if nonzero else None,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('ALL_FOUR_W_J4_CLOSED_AS_EXCLUSION_NATIVE_PASS',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def W_source(ellfresh,boundaryfresh,quarticfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=ellfresh;quartic=quarticfresh;assert quartic['status']=='ALL_FOUR_J4_CLOSED_W_ZERO_ORIGINAL_AS_EXCLUDED';boundary=boundaryfresh;W=fmpq_mpoly(boundary['actual_W_text'],a.C);lc=a.C.from_dict({(0,0,mo[2]):q for mo,q in W.to_dict().items()if mo[1]==2});J4=fmpq_mpoly(boundary['actual_leading_quartic_text'],a.C);assert lc==2*J4;units=[]
 for rec in x['working_units_factorizations']:
  for s,e in rec['factors']:
   f=fmpq_mpoly(s,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 units.append(J4);a.units=units;records=[];mapped=[];status='RUNNING';error=None;current=None
 co=lambda poly,j:a.C.from_dict({(mo[0],0,mo[2]):q for mo,q in poly.to_dict().items()if mo[1]==j})
 try:
  for idx,text in enumerate(x['source_texts']+[x['actual_P_unit_target_text']]):
   current=idx;P=a.bound(fmpq_mpoly(text,a.C))
   if not P:mapped.append('0');records.append({'source_index':idx,'actual_W_quotient':a.encode(a.Z),'actual_remainder_text':'0'});continue
   v=a.poly(P);quot=a.Z
   while v[0]and v[0].degrees()[1]>=2:
    d=int(v[0].degrees()[1]);w=a.mul(a.norm(co(v[0],d),a.pmul(v[1],lc)),a.poly(p**(d-2)));quot=a.add(quot,w);v=a.sub(v,a.mul(w,a.poly(W)))
   assert a.add(v,a.mul(quot,a.poly(W)))==a.poly(P);assert all(not mo[0]and not mo[1]for mo in v[1].to_dict());a.unit(v[1]);poly=v[0];unit=a.o
   for f in units:
    while poly and not poly.is_constant()and not poly%f:poly=poly//f;unit=a.pmul(unit,f)
   a.unit(unit);assert a.pmul(poly,unit)==v[0];scale=a.norm(v[1],unit);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(poly);mapped.append(str(poly));records.append({'source_index':idx,'actual_old_source_text':text,'actual_W_quotient':a.encode(quot),'actual_W_remainder_fraction':a.encode(v),'actual_unit_scale':a.encode(scale),'actual_remainder_text':str(poly)});print('PROPER_Z0_W_ELL_SOURCE',idx,poly.degrees(),len(poly.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  status='ALL_PROPER_Z0_W_QUADRATIC_SOURCE_NATIVE_PASS'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_W_text':str(W),'source_texts':mapped[:-1]if not error else mapped,'actual_P_unit_target_text':mapped[-1]if not error else None,'working_unit_texts':list(map(str,units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_W_SOURCE_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']

 return finish(out,a,st)

def ell_prefix(Wfresh,ellfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=Wfresh;pre=ellfresh;a.units=[fmpq_mpoly(s,a.C)for s in x['working_unit_texts']];W=fmpq_mpoly(x['actual_W_text'],a.C);Q=fmpq_mpoly(x['source_texts'][0],a.C);Qpre=fmpq_mpoly(pre['source_texts'][0],a.C);co=lambda poly,slot,j:a.C.from_dict({tuple(0 if q==slot else mo[q]for q in range(3)):v for mo,v in poly.to_dict().items()if mo[slot]==j});WP=co(W,1,2);LC=co(Q,0,1);LCpre=co(Qpre,0,2);t=k*k+1;D=t*(1-p)-2*p*p*k*k;A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;VZ=2*A*p*p-B*D
 # This prototype is restricted to VZ-unit. The pre-W LC is audited against that physical unit.
 for f,e in VZ.factor()[1]:
  f=f/f.leading_coefficient()
  if f not in a.units:a.units.append(f)
 a.unit(LCpre);sm=a.mul(a.decode(x['records'][0]['actual_unit_scale']),a.poly(ell));assert all(not mo[0]for f in sm for mo in f.to_dict());a.unit(sm[0]);a.unit(sm[1]);delta=a.sub(a.mul(a.poly(LCpre),sm),a.poly(LC));quo,rem=divmod(delta[0],W);assert not rem and a.pmul(quo,W)==delta[0]
 for f,e in LC.factor()[1]:
  f=f/f.leading_coefficient()
  if f not in a.units:a.units.append(f)
 a.unit(LC);H=a.norm(Q,LC);records=[];status='RUNNING';error=None;current=None

 def normal(v,ops):
  for idx,u in enumerate(a.units):
   while v[0]and not v[0].is_constant()and not v[0]%u:
    q=v[0]//u;assert a.pmul(q,u)==v[0];old=v;v=a.norm(q,v[1]);ops.append({'op':'divide_workingunit','unit_index':idx,'actual_old_fraction':a.encode(old),'actual_new_fraction':a.encode(v)})
  return v
 try:
  for idx in [1,15,11,2,5,6]:
   current=idx;P=fmpq_mpoly((x['source_texts']+[x['actual_P_unit_target_text']])[idx],a.C);v=a.poly(P);ops=[]
   while v[0]and v[0].degrees()[0]>=1:
    v=normal(v,ops)
    if v[0].degrees()[0]<1:break
    d=int(v[0].degrees()[0]);w=a.mul(a.norm(co(v[0],0,d),v[1]),a.poly(ell**(d-1)));old=v;v=a.sub(v,a.mul(w,H));assert a.add(v,a.mul(w,H))==old;ops.append({'op':'minus_monic_ell1_necessary','weight':a.encode(w),'actual_new_fraction':a.encode(v)});print('PROPER_W_ELL1_STEP',idx,d,v[0].degrees(),v[1].degrees(),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
   old=v;num=a.poly(v[0]);qr=a.Z
   while num[0]and num[0].degrees()[1]>=2:
    d=int(num[0].degrees()[1]);w=a.mul(a.norm(co(num[0],1,d),a.pmul(num[1],WP)),a.poly(p**(d-2)));qr=a.add(qr,w);num=a.sub(num,a.mul(w,a.poly(W)))
   assert a.add(num,a.mul(qr,a.poly(W)))==a.poly(old[0]);v=a.norm(num[0],a.pmul(num[1],old[1]));ops.append({'op':'p2_W_numerator_reduction','actual_old_fraction':a.encode(old),'actual_W_quotient':a.encode(qr),'actual_new_fraction':a.encode(v)});v=normal(v,ops);a.unit(v[1]);assert v[0].degrees()[0]<=0 and v[0].degrees()[1]<=1;records.append({'source_index':idx,'actual_reduced_fraction':a.encode(v),'actual_coefficient_vector_texts':[str(co(v[0],1,j))for j in [0,1]],'operations':ops});print('PROPER_W_TWO_COEFFICIENT_VECTOR',idx,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  status='ALL_W_ZERO_V_UNIT_MONIC_ELL1_TWO_COEFFICIENT_VECTORS_NATIVE_PASS'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'actual_LC_text':str(LC),'actual_pre_W_LC_text':str(LCpre),'actual_LC_congruence_unit_scale':a.encode(sm),'actual_LC_W_quotient':str(quo),'actual_monic_ell1_necessary':a.encode(H),'records':records,'working_unit_texts':list(map(str,a.units)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PROPER_W_ELL_MODULE_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert out['error'] is None,out['error']

 return finish(out,a,st)

def p_actions(prefixfresh,Wfresh):
 resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=prefixfresh;pre=Wfresh;W=fmpq_mpoly(pre['actual_W_text'],a.C);a.units=[fmpq_mpoly(s,a.C)for s in x['working_unit_texts']];lc=a.C.from_dict({(0,0,mo[2]):v for mo,v in W.to_dict().items()if mo[1]==2});records=[];target=None
 for rec in x['records']:
  idx=rec['source_index'];P,D=a.decode(rec['actual_reduced_fraction']);a.unit(D)
  if idx==15:target=str(P);continue
  assert idx in[1,11,2,5,6];records.append({'owner':{'source_index':idx,'p_power':0},'actual_necessary_text':str(P)})
  value=a.pmul(P,p);v=a.poly(value);qr=a.Z
  while v[0]and v[0].degrees()[1]>=2:
   d=int(v[0].degrees()[1]);co=a.C.from_dict({(0,0,mo[2]):q for mo,q in v[0].to_dict().items()if mo[1]==d});w=a.mul(a.norm(co,a.pmul(v[1],lc)),a.poly(p**(d-2)));qr=a.add(qr,w);v=a.sub(v,a.mul(w,a.poly(W)))
  assert a.add(v,a.mul(qr,a.poly(W)))==a.poly(value);a.unit(v[1]);P1=v[0];unit=a.o
  for f in a.units:
   while P1 and not P1.is_constant()and not P1%f:P1=P1//f;unit=a.pmul(unit,f)
  assert a.pmul(P1,unit)==v[0];a.unit(unit);records.append({'owner':{'source_index':idx,'p_power':1},'actual_necessary_text':str(P1),'actual_p_times_source_text':str(value),'actual_W_quotient':a.encode(qr),'actual_remainder':a.encode(v),'actual_removed_unit_text':str(unit)});print('W_PREFIX_ACTUAL_P_ACTION',idx,P1.degrees(),len(P1.to_dict()),a.products,a.maxdegrees,a.maxbits,flush=True)
 assert target and len(records)==10;out={'status':'TEN_VALID_PREFIX_W_P_ACTIONS_AND_ACTUAL_P_UNIT_NATIVE_PASS','actual_P_unit_target_text':target,'records':records,'working_unit_texts':x['working_unit_texts'],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('W_VALID_PREFIX_ACTIONS_PASS',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def positive(fresh,fixed):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('ell','p','k'));ell,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;assert fresh['status']=='TEN_VALID_PREFIX_W_P_ACTIONS_AND_ACTUAL_P_UNIT_NATIVE_PASS';assert [rec['owner']for rec in fresh['records']]==fixed['source_owners'];weights=fixed['weights'];assert len(weights)==10 and fixed['k_power']==8;T=a.bound(fmpq_mpoly(fresh['actual_P_unit_target_text'],a.C));target=a.pmul(k**8,T);total=a.z;records=[]
 for rec,wt in zip(fresh['records'],weights):
  P=a.bound(fmpq_mpoly(rec['actual_necessary_text'],a.C));w=a.bound(fmpq_mpoly(wt,a.C));assert all(not mo[0]and not mo[1]for mo in w.to_dict());product=a.pmul(P,w);total=a.bound(total+product);records.append({'owner':rec['owner'],'actual_weight_text':wt})
 assert total==target;out={'all_full_char_zero_positive_k8_actual_P_coefficients_exact':True,'actual_k_unit_power':8,'actual_P_unit_target_text':str(T),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('ALL_CLOSED_PROPER_Z0_W0_V_UNIT_POSITIVE_K8_P_NATIVE_PASS',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True);return finish(out,a,st)
