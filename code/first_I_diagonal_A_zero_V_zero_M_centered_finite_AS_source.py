"""Fresh bounded positive M-centered sources, closed F8 exclusion, rational map and finite AS bound."""
import json,time,signal,resource,hashlib
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_V_zero_M_centered_117_node_prefix_and_F8_positive_weights.json.gz'

def replay_prefix(retained_fresh,fixed):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));fresh=retained_fresh['fresh_all_sixteen_actual_closed_V_parameter_and_P_sources'];red=retained_fresh['fresh_actual_P_unit_reduction_to_377_term_N_cubic'];m=retained_fresh['fresh_global_positive_monic_N3_and_N4_frames']
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c','k'));N,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;source=[a.bound(fmpq_mpoly(t,a.C))for t in red['source_texts']];units=[]
 for rec in fresh['working_units_factorizations']:
  for text,e in rec['factorization']:
   p=fmpq_mpoly(text,a.C);p=p/p.leading_coefficient()
   if p not in units:units.append(p)
 for p in[k**3+k*k+k+3,3*k-1,fmpq_mpoly(red['actual_P_unit_target_text'],a.C),fmpq_mpoly(red['actual_old_P_target_text'],a.C)]:
  p=p/p.leading_coefficient()
  if p not in units:units.append(p)
 assert list(map(str,units))==fixed['units'];a.units=units;values={};records=[]
 for rec in fixed['nodes']:
  idx=rec['id'];op=rec['op'];ps=rec['parents'];assert all(j in values for j in ps)
  if op=='retained197_positive_monic_N3':
   hc=[a.decode(t)for t in m['actual_monic_N3_coefficients']];v=a.total(a.mul(z,a.poly(N**j))for j,z in enumerate(hc));assert not ps
  elif op=='original_necessary_monomial_multiple':
   v=a.poly(a.pmul(source[rec['source_index']],N**rec['N_power']*c**rec['c_power']));assert not ps
  elif op=='divide_proved_AS_unit':
   assert len(ps)==1;u=units[rec['unit_index']];a.unit(u);p,d=values[ps[0]];q,rem=divmod(p,u);assert not rem and a.pmul(q,u)==p;v=a.norm(q,d)
  elif op=='divide_pure_k_unit_leading_coefficient':
   assert len(ps)==1;lc=a.decode(rec['coefficient']);a.unit(lc[0]);a.unit(lc[1]);assert all(not mo[0]and not mo[1]for p in lc for mo in p.to_dict());v=a.mul(values[ps[0]],a.inv(lc))
  elif op=='necessary_minus_pure_k_unit_denominator_multiple':
   assert len(ps)==2;w=a.decode(rec['coefficient']);a.unit(w[1]);assert all(not mo[0]and not mo[1]for p in w for mo in p.to_dict());v=a.sub(values[ps[0]],a.mul(w,values[ps[1]]))
  else:raise AssertionError(op)
  assert v==a.decode(rec['actual_value']),(idx,op);a.bound(v[0]);a.bound(v[1]);a.unit(v[1]);assert all(not mo[0]and not mo[1]for mo in v[1].to_dict());values[idx]=v;records.append({'id':idx,'op':op})
 H=values[fixed['target_node']];L=values[fixed['linear_target_node']];assert H[0].degrees()[0]==2 and L[0].degrees()[0]==1
 hc=[a.norm(a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in H[0].to_dict().items()if mo[0]==j}),H[1])for j in range(3)];assert hc[2]==a.O
 out={'all_117_prefix_nodes_and_both_necessary_targets_exact':True,'actual_N2_numerator_text':str(H[0]),'actual_Nlinear_numerator_text':str(L[0]),'actual_N2_value':a.encode(H),'actual_Nlinear_value':a.encode(L),'nodes':records}
 return finish(out,a,st)

def M_centered_sources(prefix,fresh197):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;old=fmpq_mpoly_ctx.get(('N','c','k'));x={'source_texts':[prefix['actual_N2_numerator_text'],prefix['actual_Nlinear_numerator_text']]+fresh197['fresh_actual_P_unit_reduction_to_377_term_N_cubic']['source_texts'][:2]};A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;t=k*k+1;U=(A+B*k*k)//t;assert a.pmul(t,U)==A+B*k*k;Nimage=a.norm(m-2*U*c,A);newunit=m;units=[m,c,c-1];seed=fresh197['fresh_all_sixteen_actual_closed_V_parameter_and_P_sources']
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
  p=fmpq_mpoly(text,old);deg=int(p.degrees()[0]);co=[a.poly(a.bound(a.C.from_dict({(0,at[1],at[2]):v for at,v in p.to_dict().items()if at[0]==j})))for j in range(deg+1)];value=co[-1]
  for j in range(deg-1,-1,-1):value=a.add(a.mul(value,Nimage),co[j])
  a.unit(value[1]);v=value[0];removed=a.o
  for f in units:
   while v and not v.is_constant()and not v%f:v=v//f;removed=a.pmul(removed,f)
  scale=a.norm(value[1],removed);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(value,scale)==a.poly(v);polys.append(str(v));records.append({'source_index':idx,'actual_transformed_fraction':a.encode(value),'actual_unit_scale':a.encode(scale),'actual_necessary_source_text':str(v)});print('V0_M_CENTERED_SOURCE',idx,v.degrees(),len(v.to_dict()),'factors',[(str(f)if len(f.to_dict())<15 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in v.factor()[1]],flush=True)
 assert a.add(a.mul(a.poly(A),Nimage),a.poly(2*U*c))==a.poly(m);Mnum=a.sub(a.mul(a.poly(t),a.add(a.mul(a.poly(A),Nimage),a.poly(2*B*c))),a.poly(2*c*(B-A)));assert Mnum==a.poly(t*m);a.unit(A);a.unit(t);out={'source_texts':polys,'actual_P_unit_target_text':'1','target_is_physical_M_unit':True,'N_image':a.encode(Nimage),'working_unit_texts':list(map(str,units)),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def shared_cubic_elimination(centered):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=centered;source=[a.bound(fmpq_mpoly(t,a.C))for t in x['source_texts']];a.units=[fmpq_mpoly(t,a.C)for t in x['working_unit_texts']];base=source[2]
 def co(p,slot,j):return a.bound(a.C.from_dict({tuple(0 if q==slot else mo[q]for q in range(3)):v for mo,v in p.to_dict().items()if mo[slot]==j}))
 baseLC=co(base,1,3);records=[];mapped=[]
 for idx in[0,1]:
  ratio=a.norm(co(source[idx],1,3),baseLC);assert all(not mo[0]and not mo[1]for t in ratio for mo in t.to_dict());a.unit(ratio[1]);R=a.sub(a.poly(source[idx]),a.mul(ratio,a.poly(base)));assert R[0].degrees()[1]<=2;Q,rem=divmod(R[0],m);assert not rem and a.pmul(Q,m)==R[0];v=a.norm(Q,R[1]);removed=a.o
  for u in a.units:
   while v[0]and not v[0].is_constant()and not v[0]%u:
    q=v[0]//u;assert a.pmul(q,u)==v[0];v=a.norm(q,v[1]);removed=a.pmul(removed,u)
  assert a.mul(a.mul(v,a.poly(removed)),a.poly(m))==R;polys=v[0];mapped.append(str(polys));record={'source_index':idx,'actual_positive_base_weight':a.encode(ratio),'actual_c_cubic_eliminated_fraction':a.encode(R),'actual_M_removed_unit_factor_text':str(removed),'actual_new_necessary_fraction':a.encode(v)};records.append(record);print('V0_M_UNIT_C_CUBIC_ELIMINATION',idx,v[0].degrees(),v[1].degrees(),len(v[0].to_dict()),'factors',[(str(f)if len(f.to_dict())<15 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in v[0].factor()[1]],flush=True)
 out={'source_texts':mapped,'actual_P_unit_target_text':'1','unit_texts':x['working_unit_texts'],'records':records,'all_c_cubic_positive_elimination_and_M_unit_division_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def second_c_elimination(shared):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=shared;P,Q=[a.bound(fmpq_mpoly(t,a.C))for t in x['source_texts']];a.units=[fmpq_mpoly(t,a.C)for t in x['unit_texts']]
 def co(poly,slot,j):return a.C.from_dict({tuple(0 if q==slot else mo[q]for q in range(3)):v for mo,v in poly.to_dict().items()if mo[slot]==j})
 L0=co(P,1,2);L1=co(Q,1,2);g=L0.gcd(L1);w0=L1//g;w1=L0//g;H=a.bound(a.pmul(w0,P)-a.pmul(w1,Q));assert H.degrees()[1]<=1;print('SECOND_C_ELIM',H.degrees(),len(H.to_dict()),'L0_L1_gcd',g,'factors',[(str(f)if len(f.to_dict())<18 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in H.factor()[1]],flush=True);raw=H;removed=a.o
 for u in a.units:
  while H and not H.is_constant()and not H%u:H=H//u;removed=a.pmul(removed,u)
 assert a.pmul(removed,H)==raw;a.unit(removed);print('SECOND_C_ELIM_PRIMITIVE',H.degrees(),len(H.to_dict()),str(H)if len(H.to_dict())<40 else'',flush=True);out={'source_texts':[str(P),str(Q),str(H)],'actual_c2_leading_gcd_text':str(g),'actual_positive_weights':[str(w0),str(-w1)],'actual_raw_new_necessity_text':str(raw),'actual_removed_AS_unit_text':str(removed),'actual_new_necessity_text':str(H),'all_second_c_elimination_and_unit_multiplybacks_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def linear_M_resultant(shared):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=shared;P,Q=[a.bound(fmpq_mpoly(t,a.C))for t in x['source_texts']];a.units=[fmpq_mpoly(t,a.C)for t in x['unit_texts']]
 def co(poly,j):return a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in poly.to_dict().items()if mo[0]==j})
 L0,L1=co(P,1),co(Q,1);C0,C1=co(P,0),co(Q,0);g=L0.gcd(L1);R=a.bound(a.pmul(L1//g,C0)-a.pmul(L0//g,C1));assert not R.degrees()[0];raw=R;removed=a.o
 for f in a.units:
  while R and not R.is_constant()and not R%f:R=R//f;removed=a.pmul(removed,f)
 assert a.pmul(removed,R)==raw;a.unit(removed);print('LINEAR_M_RESULTANT',raw.degrees(),len(raw.to_dict()),'primitive',R.degrees(),len(R.to_dict()),'factors',[(str(f)if len(f.to_dict())<18 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in R.factor()[1]],flush=True);out={'all_linear_resultant_positive_coefficients_and_unit_multiplybacks_exact':True,'actual_source_texts':x['source_texts'],'actual_M_leading_gcd_text':str(g),'actual_positive_weights':[str(L1//g),str(-L0//g)],'actual_raw_resultant_text':str(raw),'actual_removed_AS_unit_text':str(removed),'actual_primitive_parameter_necessity_text':str(R),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def rational_map_and_finite_bound(second,parameter,centered):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('m','c','k'));m,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=second;y=parameter;seed=centered;a.units=[fmpq_mpoly(t,a.C)for t in seed['working_unit_texts']];q8=k**8+2*k**5+6*k**4+16*k**3+8*k*k-10*k+1;a.units.append(q8);Hraw=a.bound(fmpq_mpoly(x['actual_new_necessity_text'],a.C));Rraw=a.bound(fmpq_mpoly(y['actual_primitive_parameter_necessity_text'],a.C));H=Hraw//q8;R=Rraw//q8;assert a.pmul(H,q8)==Hraw and a.pmul(R,q8)==Rraw;assert H.degrees()[0]==H.degrees()[1]==R.degrees()[1]==1 and not R.degrees()[0]
 def co(poly,slot,j):return a.C.from_dict({tuple(0 if z==slot else mo[z]for z in range(3)):v for mo,v in poly.to_dict().items()if mo[slot]==j})
 R1,R0=co(R,1,1),co(R,1,0);assert R1.gcd(R0).is_constant();cimage=a.norm(-R0,R1);assert a.add(a.mul(a.poly(R1),cimage),a.poly(R0))==a.Z
 J=co(H,0,1);constant=co(H,0,0);Q,rem=divmod(constant,c);assert not rem and a.pmul(Q,c)==constant;assert all(not mo[0]and not mo[1]for mo in Q.to_dict());s,ff=Q.factor();back=a.C.constant(s);foreign=[]
 for f,e in ff:
  for j in range(e):back=a.pmul(back,f)
  try:a.unit(f)
  except AssertionError:foreign.append({'text':str(f),'degree':int(f.degrees()[2]),'multiplicity':int(e)})
 assert back==Q;assert sorted(f['degree']for f in foreign)==[6,20];J1,J0=co(J,1,1),co(J,1,0);Jimage=a.add(a.mul(a.poly(J1),cimage),a.poly(J0));Q_c=a.mul(a.poly(Q),cimage);mimage=a.neg(a.mul(Q_c,a.inv(Jimage)));assert a.add(a.mul(mimage,Jimage),Q_c)==a.Z
 base=fmpq_mpoly(seed['source_texts'][2],a.C);em,ec=int(base.degrees()[0]),int(base.degrees()[1]);dmN,dmD=int(mimage[0].degrees()[2]),int(mimage[1].degrees()[2]);dcN,dcD=int(cimage[0].degrees()[2]),int(cimage[1].degrees()[2]);bound=max(int(mo[0])*dmN+(em-int(mo[0]))*dmD+int(mo[1])*dcN+(ec-int(mo[1]))*dcD+int(mo[2])for mo in base.to_dict())
 def value_k(poly,kv):
  assert all(not mo[0]and not mo[1]for mo in poly.to_dict());v=fmpq(0)
  for mo,q in poly.to_dict().items():v+=q*kv**int(mo[2])
  a.bound(a.C.constant(v));return v
 def value_fraction(v,kv):
  den=value_k(v[1],kv);assert den;return value_k(v[0],kv)/den
 kv=fmpq(2);mv=value_fraction(mimage,kv);cv=value_fraction(cimage,kv);assert value_k(Q,kv);witness=fmpq(0)
 for mo,q in base.to_dict().items():witness+=q*mv**int(mo[0])*cv**int(mo[1])*kv**int(mo[2]);a.bound(a.C.constant(witness))
 assert witness;exceptional=sum(q['degree']for q in foreign);candidatebound=2*(bound+2*exceptional);print('V0_AS_RATIONAL_CURVE_FINITE_BOUND','cdegs',cimage[0].degrees(),cimage[1].degrees(),'mdegs',mimage[0].degrees(),mimage[1].degrees(),'eta_degree_bound',bound,'exceptional_q_degrees',foreign,'normalized_candidate_bound_both_u',candidatebound,'witness_bits',max(abs(int(witness.numerator)).bit_length(),int(witness.denominator).bit_length()),flush=True)
 out={'all_rational_c_M_maps_and_exact_nonzero_witness_verified':True,'actual_c_linear_necessary_text':str(R),'actual_m_c_bilinear_necessary_text':str(H),'actual_c_linear_coefficient_gcd_text':str(R0.gcd(R1)),'actual_c_image':a.encode(cimage),'actual_m_image_on_Q_unit':a.encode(mimage),'actual_Q_unit_branch_text':str(Q),'actual_Q_nonphysical_factors':foreign,'actual_remaining_base_necessity_text':str(base),'unexpanded_eta_numerator_degree_bound':bound,'eta_clear_denominator_m_power':em,'eta_clear_denominator_c_power':ec,'rational_map_num_den_degrees':{'m':[dmN,dmD],'c':[dcN,dcD]},'eta_definition':'clear mDen^em*cDen^ec in actualbaseQ0(mNum/mDen,cNum/cDen,k); polynomial is NOT expanded. Standardcompositiondegreebound+exactk2nonzero witness provesfinitezeros,notanallclosedASexclusionorhighdegreecoefficientreplay.','exact_witness_k':str(kv),'exact_witness_m':str(mv),'exact_witness_c':str(cv),'exact_witness_base_necessity_value':str(witness),'exceptional_Q_root_bound':exceptional,'normalized_AS_candidate_bound_both_u_per_Nak_sign':candidatebound,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 return finish(out,a,st)

def F8_closed_source(fresh):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c','k'));N,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;q=k**8+2*k**5+6*k**4+16*k**3+8*k*k-10*k+1;assert q.factor()[1]==[(q,1)];kv=fmpq_poly([0,1]);qu=kv**8+2*kv**5+6*kv**4+16*kv**3+8*kv*kv-10*kv+1;Au=(kv*kv-1)*(kv**3-kv*kv+3*kv-1);Bu=kv**6+kv**5+4*kv**4+4*kv**3+3*kv*kv-kv;g,s,t=Au.xgcd(qu);assert g==1;Ainv=a.C.from_dict({(0,0,i):v for i,v in enumerate(s.coeffs())});A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k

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
  assert rem==a.pmul(U,v);source.append(str(v));records.append({'index':idx,'actual_old_polynomial_text':text,'minpoly_division_quotient_text':str(quo),'unit_content_text':str(U)});print('V0_F8_SOURCE',idx,v.degrees(),len(v.to_dict()),flush=True)
 D=a.o
 for f in units:D=mul(D,f)
 out={'minpoly':str(q),'degree':8,'actual_r_text':str(r),'actual_n_text':str(n),'actual_M_text':str(M),'actual_working_unit_texts':list(map(str,units)),'source_texts':source[:-1],'actual_P_unit_target_text':source[-1],'unit_D_text':str(D),'records':records,'all_source_minpoly_and_physical_maps_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits}
 return finish(out,a,st)

def F8_positive(fresh,fixed):
 tag='F8'
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();x=fresh;names=('N','c','k');a=Arithmetic();a.C=fmpq_mpoly_ctx.get(names);a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*len(names);q=fmpq_mpoly(fresh['minpoly'],a.C);weights=fixed['F8_positive_weights'];assert len(weights)==len(x['source_texts']);out=a.z;records=[]
 for idx,(text,wt)in enumerate(zip(x['source_texts'],weights)):
  p=a.bound(fmpq_mpoly(text,a.C));w=a.bound(fmpq_mpoly(wt,a.C))
  if q is not None:assert w.degrees()[2]<8
  prod=a.pmul(p,w)
  if q is None:rem=prod;qh=None
  else:
   quotient,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quotient,q)+rem);qh=hashlib.sha256(str(quotient).encode()).hexdigest()
  out=a.bound(out+rem);records.append({'weight_sha256':hashlib.sha256(wt.encode()).hexdigest(),'q_division_hash':qh})
 power=fixed['F8_D_power'];assert power==0;T=a.bound(fmpq_mpoly(x['actual_P_unit_target_text'],a.C));assert out==T;result={'tag':tag,'all_char_zero_positive_P_coefficients_exact':True,'all_product_minpoly_division_multiplybacks_exact':True,'target_D_power':power,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_V0_SPECTRAL_CLOSED_AS_EXCLUSION',tag,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(result,a,st)
