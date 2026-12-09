"""Four complete closed coefficient fields and fresh M-adic actual-Q/P parameter reduction."""
import json,time,signal,resource,hashlib
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_V_zero_U6_F18_Q6_Q20_closed_positive_weights.json.gz'

def closed_source(fresh,fixed):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c','k'));N,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;q=fmpq_mpoly(fixed['minpoly_text'],a.C);assert q.factor()[1]==[(q,1)];kv=fmpq_poly([0,1]);qu=fmpq_poly([q.to_dict().get((0,0,j),0)for j in range(fixed['degree']+1)]);Au=(kv*kv-1)*(kv**3-kv*kv+3*kv-1);Bu=kv**6+kv**5+4*kv**4+4*kv**3+3*kv*kv-kv;g,s,t=Au.xgcd(qu);assert g==1;Ainv=a.C.from_dict({(0,0,i):v for i,v in enumerate(s.coeffs())});A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k

 def reduce(p):
  quo,rem=divmod(a.bound(p),q);assert a.bound(a.pmul(quo,q)+rem)==p;return a.bound(rem)
 def mul(p,v):return reduce(a.pmul(p,v))
 assert reduce(mul(A,Ainv)-a.o)==a.z;r=mul(B,Ainv);tt=reduce(k*k+1);n=reduce(N-r*c);M=reduce(mul(tt,reduce(N+2*r*c))-2*c*(r-1));E=reduce(r*c+1);units=[c,c-1,E,n,n-1,n+1,n-3,M]
 for p in[r,r-1,r+1,k,k-1,k+1,tt,k*k-2*k-1,reduce(r*k-k*k-k-1)]:
  assert all(not m[0]and not m[1]for m in p.to_dict());assert p.gcd(q).is_constant()
 x=fresh;source=[];records=[]
 for idx,text in enumerate(x['source_texts']+[x['actual_P_unit_target_text']]):
  p=a.bound(fmpq_mpoly(text,a.C));quo,rem=divmod(p,q);assert p==a.bound(a.pmul(quo,q)+rem);U=a.o;v=rem
  # Only exact QQ[N,c,k] divisions by c,c-1 are needed here; the full field units are kept in D.
  for f in[c,c-1]:
   while v and not v.is_constant()and not v%f:v=v//f;U=a.pmul(U,f)
  assert rem==a.pmul(U,v);source.append(str(v));records.append({'index':idx,'actual_old_polynomial_text':text,'minpoly_division_quotient_text':str(quo),'unit_content_text':str(U)});print('V0_D3_SOURCE',idx,v.degrees(),len(v.to_dict()),flush=True)
 D=a.o
 for f in units:D=mul(D,f)
 out={'minpoly':str(q),'degree':fixed['degree'],'actual_r_text':str(r),'actual_n_text':str(n),'actual_M_text':str(M),'actual_working_unit_texts':list(map(str,units)),'source_texts':source[:-1],'actual_P_unit_target_text':source[-1],'unit_D_text':str(D),'records':records,'all_source_minpoly_and_physical_maps_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits}
 return finish(out,a,st)

def positive(tag,fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();x=fresh;names=('N','c','k');a=Arithmetic();a.C=fmpq_mpoly_ctx.get(names);a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*len(names);q=fmpq_mpoly(fresh['minpoly'],a.C);weights=fixed['weights'];assert len(weights)==len(x['source_texts']);out=a.z;records=[]
 for idx,(text,wt)in enumerate(zip(x['source_texts'],weights)):
  p=a.bound(fmpq_mpoly(text,a.C));w=a.bound(fmpq_mpoly(wt,a.C))
  if q is not None:assert w.degrees()[2]<fixed['degree']
  prod=a.pmul(p,w)
  if q is None:rem=prod;qh=None
  else:
   quotient,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quotient,q)+rem);qh=hashlib.sha256(str(quotient).encode()).hexdigest()
  out=a.bound(out+rem);records.append({'weight_sha256':hashlib.sha256(wt.encode()).hexdigest(),'q_division_hash':qh})
 power=fixed['power'];assert power==0;T=a.bound(fmpq_mpoly(x['actual_P_unit_target_text'],a.C));assert out==T;result={'tag':tag,'all_char_zero_positive_P_coefficients_exact':True,'all_product_minpoly_division_multiplybacks_exact':True,'target_D_power':power,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_V0_SPECTRAL_CLOSED_AS_EXCLUSION',tag,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(result,a,st)

def all_M_sources(fresh197):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;old=fmpq_mpoly_ctx.get(('N','c','k'));x=dict(fresh197['fresh_actual_P_unit_reduction_to_377_term_N_cubic']);x['source_texts']=list(x['source_texts'])+[x['actual_P_unit_target_text']];A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;t=k*k+1;U=(A+B*k*k)//t;assert a.pmul(t,U)==A+B*k*k;Nimage=a.norm(m-2*U*c,A);newunit=m;units=[m,c,c-1];seed=fresh197['fresh_all_sixteen_actual_closed_V_parameter_and_P_sources']
 for rec in seed['working_units_factorizations']:
  for text,e in rec['factorization']:
   p=fmpq_mpoly(text,old)
   if all(not at[0]and not at[1]for at in p.to_dict()):
    f=a.C.from_dict(p.to_dict());f=f/f.leading_coefficient()
    if f not in units:units.append(f)
 for f in[k**3+k*k+k+3,3*k-1]:
  f=f/f.leading_coefficient()
  if f not in units:units.append(f)
 a.units=units;polys=[];records=[]
 for idx,text in enumerate(x['source_texts']):
  p=fmpq_mpoly(text,old)
  if not p:polys.append('0');records.append({'source_index':idx,'actual_necessary_source_text':'0'});continue
  deg=int(p.degrees()[0]);co=[a.poly(a.bound(a.C.from_dict({(0,at[1],at[2]):v for at,v in p.to_dict().items()if at[0]==j})))for j in range(deg+1)];value=co[-1]
  for j in range(deg-1,-1,-1):value=a.add(a.mul(value,Nimage),co[j])
  a.unit(value[1]);v=value[0];removed=a.o
  for f in units:
   while v and not v.is_constant()and not v%f:v=v//f;removed=a.pmul(removed,f)
  scale=a.norm(value[1],removed);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(value,scale)==a.poly(v);polys.append(str(v));records.append({'source_index':idx,'actual_transformed_fraction':a.encode(value),'actual_unit_scale':a.encode(scale),'actual_necessary_source_text':str(v)});print('V0_M_CENTERED_SOURCE',idx,v.degrees(),len(v.to_dict()),'factors',[(str(f)if len(f.to_dict())<15 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in v.factor()[1]],flush=True)
 assert a.add(a.mul(a.poly(A),Nimage),a.poly(2*U*c))==a.poly(m);out={'source_texts':polys,'actual_P_unit_target_text':'1','target_is_physical_M_unit':True,'N_image':a.encode(Nimage),'working_unit_texts':list(map(str,units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def regularize_M_zero_sections(fresh):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=fresh;source=[a.bound(fmpq_mpoly(t,a.C))for t in x['source_texts']];base=source[0];a.units=[fmpq_mpoly(t,a.C)for t in x['working_unit_texts']]+[k**6+k**5+3*k**4+4*k**3-k*k-3*k+1];records=[];error=None;status='RUNNING';current=None

 def co(poly,slot,j):return a.bound(a.C.from_dict({tuple(0 if z==slot else mo[z]for z in range(3)):q for mo,q in poly.to_dict().items()if mo[slot]==j}))
 barbase=co(base,0,0);lc=co(barbase,1,3)
 def division(bar):
  v=a.poly(bar);quot=a.Z
  while v[0]and v[0].degrees()[1]>=3:
   deg=int(v[0].degrees()[1]);leading=a.norm(co(v[0],1,deg),v[1]);weight=a.mul(a.mul(leading,a.inv(a.poly(lc))),a.poly(c**(deg-3)));quot=a.add(quot,weight);v=a.sub(v,a.mul(weight,a.poly(barbase)))
  assert a.add(a.mul(quot,a.poly(barbase)),v)==a.poly(bar);return quot,v

 def normal(poly):
  removed=a.o
  for f in a.units:
   while poly and not poly.is_constant()and not poly%f:q=poly//f;assert a.pmul(q,f)==poly;poly=q;removed=a.pmul(removed,f)
  a.unit(removed);return a.bound(poly),removed
 try:
  for idx in[1,15,2,5,6,11,7,8,9,12,13,14]:
   current=idx;p=source[idx]
   if not p:continue
   steps=[];kind='ASunit_target'if idx==15 else'ASnecessity';initial=p
   for iteration in range(5):
    bar=co(p,0,0);quot,rem=division(bar);num,den=quot
    if kind=='ASunit_target':
     try:a.unit(den)
     except AssertionError:steps.append({'status':'UNKNOWN_K_DENOMINATOR_TARGET_UNIT_BRANCH_REQUIRED','den_text':str(den)});break
    W=a.bound(a.pmul(den,p)-a.pmul(num,base));barW=co(W,0,0);assert a.poly(barW)==a.mul(a.poly(den),rem)
    if rem[0]:
     q,U=normal(W);steps.append({'status':'NONZERO_ZERO_SECTION_REMAINDER_NO_M_DIVISION','positive_Q_weight_text':str(den),'positive_base_weight_text':str(-num),'actual_new_fraction':a.encode(a.norm(q,den)),'removed_AS_unit_text':str(U),'actual_zero_section_remainder':a.encode(rem)});p=q;break
    q,r=divmod(W,m);assert not r and a.pmul(q,m)==W;q,U=normal(q);assert a.pmul(a.pmul(m,U),q)==W
    steps.append({'status':'EXACT_POSITIVE_ZERO_SECTION_M_UNIT_DIVISION','positive_Q_weight_text':str(den),'positive_base_weight_text':str(-num),'removed_AS_unit_text':str(U),'actual_result_text':str(q)})
    print('M_ZERO_SECTION_REGULARIZED_STEP',idx,iteration,'before',p.degrees(),'after',q.degrees(),'terms',len(q.to_dict()),'den',str(den),'products',a.products,'max',a.maxdegrees,a.maxbits,flush=True)
    olddegree=int(p.degrees()[0]);p=q
    if not p or p.degrees()[0]<0 or p.degrees()[0]>=olddegree:break
   records.append({'source_index':idx,'kind':kind,'actual_old_source_text':str(initial),'steps':steps,'actual_final_source_text':str(p)});print('M_ZERO_SECTION_REGULARIZED_ROW',idx,kind,p.degrees(),len(p.to_dict()),flush=True)
  status='ALL_SELECTED_Q_P_ZERO_SECTION_REGULARIZATIONS_EXACT'
 except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE_NOT_FULL_PROOF';error={'source_index':current,'type':type(e).__name__,'message':str(e)}
 finally:
  signal.alarm(0);out={'status':status,'error':error,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 assert out['status']=='ALL_SELECTED_Q_P_ZERO_SECTION_REGULARIZATIONS_EXACT',out['error']
 return finish(out,a,st)

def direct_monic_and_P_linear(fresh,regularized):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=fresh;reg=regularized;rows={r['source_index']:r for r in reg['records']};base=a.bound(fmpq_mpoly(x['source_texts'][0],a.C));G=a.bound(fmpq_mpoly(rows[1]['steps'][0]['actual_result_text'],a.C));a.units=[fmpq_mpoly(t,a.C)for t in x['working_unit_texts']]+[k**6+k**5+3*k**4+4*k**3-k*k-3*k+1]
 def co(poly,slot,j):return a.bound(a.C.from_dict({tuple(0 if z==slot else mo[z]for z in range(3)):v for mo,v in poly.to_dict().items()if mo[slot]==j}))
 L0,L1=co(base,0,2),co(G,0,2);g1,g0=co(L0,1,1),co(L0,1,0);f1,f0=co(L1,1,1),co(L1,1,0);delta=a.bound(a.pmul(g1,f0)-a.pmul(g0,f1));a.unit(delta);w0=a.norm(-f1,delta);w1=a.norm(g1,delta);assert a.add(a.mul(w0,a.poly(L0)),a.mul(w1,a.poly(L1)))==a.O;H=a.add(a.mul(w0,a.poly(base)),a.mul(w1,a.poly(G)));assert a.norm(co(H[0],0,2),H[1])==a.O
 for v in[w0,w1,H]:a.unit(v[1])
 print('DIRECT_M_MONIC_QUADRATIC',H[0].degrees(),H[1].degrees(),len(H[0].to_dict()),a.products,a.maxdegrees,a.maxbits,flush=True);records=[]
 for idx in[1,15]:
  P=a.bound(fmpq_mpoly(rows[idx]['actual_final_source_text'],a.C));lc=a.poly(co(P,0,2));R=a.sub(a.poly(P),a.mul(lc,H));assert R[0].degrees()[0]<=1;assert a.add(R,a.mul(lc,H))==a.poly(P);a.unit(R[1]);v=R[0];removed=a.o
  for u in a.units:
   while v and not v.is_constant()and not v%u:v=v//u;removed=a.pmul(removed,u)
  assert a.pmul(removed,v)==R[0];a.unit(removed);r=a.norm(v,R[1]);records.append({'source_index':idx,'kind':'ASunit_target'if idx==15 else'ASnecessity','actual_subtracted_monic_N2_coefficient':a.encode(lc),'actual_unit_removed_text':str(removed),'actual_linear_fraction':a.encode(r)});print('REGULARIZED_M_LINEAR',idx,r[0].degrees(),r[1].degrees(),len(r[0].to_dict()),a.products,a.maxdegrees,a.maxbits,flush=True)
 out={'all_direct_monic_N2_positive_and_regularized_P_linear_coefficients_exact':True,'actual_LC_determinant_text':str(delta),'actual_positive_monic_N2_weights':list(map(a.encode,[w0,w1])),'actual_monic_N2_fraction':a.encode(H),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def remove_P_c_quartic(fresh,direct,fixedF18):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 linear={'records':[dict(r,actual_linear_remainder=r['actual_linear_fraction'])for r in direct['records']]}
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=linear;seed=fresh;rows={r['source_index']:r for r in x['records']};q18=fmpq_mpoly(fixedF18['minpoly_text'],a.C);a.units=[fmpq_mpoly(t,a.C)for t in seed['working_unit_texts']]+[k**6+k**5+3*k**4+4*k**3-k*k-3*k+1,q18];Qraw=a.decode(rows[1]['actual_linear_remainder']);Q=a.norm(Qraw[0]//q18,Qraw[1]);assert a.pmul(Q[0],q18)==Qraw[0];P=a.decode(rows[15]['actual_linear_remainder'])
 def co(poly,j):return a.C.from_dict({(mo[0],0,mo[2]):v for mo,v in poly.to_dict().items()if mo[1]==j})
 LcQ=a.norm(co(Q[0],4),Q[1]);a.unit(LcQ[0]);a.unit(LcQ[1]);ratio=a.mul(a.norm(co(P[0],4),P[1]),a.inv(LcQ));assert all(not mo[0]and not mo[1]for p in ratio for mo in p.to_dict());a.unit(ratio[1]);R=a.sub(P,a.mul(ratio,Q));assert R[0].degrees()[1]<=3;assert a.add(R,a.mul(ratio,Q))==P;v=R[0];removed=a.o
 for u in a.units:
  while v and not v.is_constant()and not v%u:v=v//u;removed=a.pmul(removed,u)
 assert a.pmul(removed,v)==R[0];a.unit(removed);r=a.norm(v,R[1]);print('P_C_QUARTIC_ELIMINATION',r[0].degrees(),r[1].degrees(),len(r[0].to_dict()),'factors',[(str(f)if len(f.to_dict())<18 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in r[0].factor()[1]],flush=True);out={'all_P_minus_necessary_c_quartic_and_unit_coefficients_exact':True,'actual_Q1_F18_division_fraction':a.encode(Q),'actual_Q1_c4_leading_unit_fraction':a.encode(LcQ),'actual_positive_Q1_weight':a.encode(ratio),'actual_removed_AS_unit_text':str(removed),'actual_P_unit_lower_c_fraction':a.encode(r),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def P_parameter_unit(fresh,finite200,lowerP,cases):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;seed=fresh;x=finite200;y=lowerP;H=a.bound(fmpq_mpoly(x['actual_m_c_bilinear_necessary_text'],a.C));P=a.decode(y['actual_P_unit_lower_c_fraction']);a.units=[fmpq_mpoly(t,a.C)for t in seed['working_unit_texts']]+[k**6+k**5+3*k**4+4*k**3-k*k-3*k+1,k**8+2*k**5+6*k**4+16*k**3+8*k*k-10*k+1,fmpq_mpoly(cases['F18']['minpoly_text'],a.C),fmpq_mpoly(cases['Q6']['minpoly_text'],a.C),fmpq_mpoly(cases['Q20']['minpoly_text'],a.C)];A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;a.units.append(B*c+A)
 def co(poly,j):return a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in poly.to_dict().items()if mo[0]==j})
 J,C0=co(H,1),co(H,0);Q,rem=divmod(C0,c);assert not rem;a.unit(Q);assert H==a.bound(a.pmul(m,J)+a.pmul(c,Q));a.units.append(J);lcP=a.norm(co(P[0],1),P[1]);R=a.sub(a.mul(a.poly(J),P),a.mul(lcP,a.poly(H)));assert not R[0].degrees()[0];assert a.add(R,a.mul(lcP,a.poly(H)))==a.mul(a.poly(J),P);v=R[0];removed=a.o
 for u in a.units:
  while v and not v.is_constant()and not v%u:v=v//u;removed=a.pmul(removed,u)
 assert a.pmul(removed,v)==R[0];a.unit(removed);value=a.norm(v,R[1]);print('P_PARAMETER_UNIT',value[0].degrees(),value[1].degrees(),len(value[0].to_dict()),'factors',[(str(f)if len(f.to_dict())<18 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in value[0].factor()[1]],flush=True);out={'all_P_parameter_unit_positive_elimination_and_unit_multiplybacks_exact':True,'actual_derived_AS_unit_J_text':str(J),'actual_Q_physical_unit_text':str(Q),'actual_P_unit_multiplier_text':str(J),'actual_subtracted_necessary_H_weight':a.encode(lcP),'actual_removed_AS_unit_text':str(removed),'actual_parameter_P_unit_fraction':a.encode(value),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)
