"""Fresh proper closed-V full source, two spectral closed poles and global monic frames."""
import json,time,signal,resource,math
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def full_source(retained):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','r','c','k'));N,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;oldctx=fmpq_mpoly_ctx.get(('n','r','c','k'));x=retained;mu=x['fresh_M_unit_phase_and_original_parameter_necessities'];lin=x['fresh_smaller_parameter_necessities_and_actual_P_unit_target'];inputs=[mu['necessary_scalar_texts'][4]]+lin['necessary_scalar_texts']+[lin['actual_P_unit_target_text']]
 def shift(p,image):
  degree=max([0]+[int(m[0])for m in p.to_dict()]);v=a.z
  for j in range(degree,-1,-1):v=a.bound(a.pmul(v,image)+a.C.from_dict({(0,)+m[1:]:q for m,q in p.to_dict().items()if m[0]==j}))
  return v
 chosen=list(range(16));shifted=[];shiftrecords=[]
 for idx in chosen:
  raw=a.C.from_dict(fmpq_mpoly(inputs[idx],oldctx).to_dict());p=shift(raw,N-r*c);assert shift(p,N+r*c)==raw;shifted.append(p);shiftrecords.append({'source_index':idx,'raw_old_polynomial_text':str(raw),'shifted_text':str(p)});print('V0_N_SHIFT',idx,p.degrees(),len(p.to_dict()),a.products,a.maxdegrees,a.maxbits,flush=True)
 b=Arithmetic();b.C=fmpq_mpoly_ctx.get(('N','c','k'));NN,cc,kk=b.C.gens();b.z=b.C.constant(0);b.o=b.C.constant(1);b.Z=(b.z,b.o);b.O=(b.o,b.o);b.maxdegrees=[0]*3;t=kk*kk+1;A=(kk*kk-1)*(kk**3-kk*kk+3*kk-1);B=kk**6+kk**5+4*kk**4+4*kk**3+3*kk*kk-kk;assert A.gcd(B).is_constant();delta=b.norm(B,A);nnum=A*NN-B*cc;Mnum=t*(A*NN+2*B*cc)-2*cc*(B-A);Knum=kk*B-A*(kk*kk+kk+1);units_raw=[A,B,B-A,B+A,cc,cc-1,B*cc+A,nnum,nnum-A,nnum+A,nnum-3*A,Mnum,Knum,kk,kk-1,kk+1,t,kk*kk-2*kk-1];units=[];factors=[]
 for raw in units_raw:
  scalar,ff=raw.factor();back=b.C.constant(scalar)
  for f,e in ff:
   for j in range(e):back=b.pmul(back,f)
   monic=f/f.leading_coefficient()
   if all(monic!=old for old in units):units.append(monic)
  assert back==raw;factors.append({'unit_text':str(raw),'factorization':[(str(f),int(e))for f,e in ff]})
 b.units=units
 for v in units_raw:b.unit(v)
 records=[];mapped=[]
 for idx,p in zip(chosen,shifted):
  if not p:
   mapped.append(b.z);records.append({'source_index':idx,'actual_r_synthetic_quotient':[],'actual_unit_scale':b.encode(b.O),'actual_normalized_source_text':'0'});continue
  degree=int(p.degrees()[1]);co=[b.poly(b.bound(b.C.from_dict({(m[0],m[2],m[3]):q for m,q in p.to_dict().items()if m[1]==j})))for j in range(degree+1)];Q=[b.Z for j in range(max(1,degree))];acc=co[-1]
  for j in range(degree-1,-1,-1):Q[j]=acc;acc=b.add(co[j],b.mul(delta,acc))
  back=[b.Z for j in range(degree+1)];back[0]=acc
  for j,q in enumerate(Q):
   back[j]=b.sub(back[j],b.mul(delta,q));back[j+1]=b.add(back[j+1],q)
  assert back==co,'FULL_R_SYNTHETIC_MULTIPLYBACK';b.unit(acc[1]);poly=acc[0];U=b.o
  if poly:
   for f in b.units:
    while not poly.is_constant()and not poly%f:poly=poly//f;U=b.pmul(U,f)
  scale=b.norm(acc[1],U);b.unit(scale[0]);b.unit(scale[1]);assert b.mul(acc,scale)==b.poly(poly);mapped.append(poly);records.append({'source_index':idx,'actual_r_synthetic_quotient':list(map(b.encode,Q)),'actual_unit_scale':b.encode(scale),'actual_normalized_source_text':str(poly)});print('V0_SMALL_PARAMETER',idx,poly.degrees(),len(poly.to_dict()),b.products,b.maxdegrees,b.maxbits,time.monotonic()-st,flush=True)
 g=mapped[0].gcd(mapped[1]);gall=g.gcd(mapped[2]);print('V0_GCD_FIRST_TWO',g.degrees(),len(g.to_dict()),[(str(f)if len(f.to_dict())<30 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in g.factor()[1]],flush=True);print('V0_GCD_THREE',gall.degrees(),len(gall.to_dict()),[(str(f)if len(f.to_dict())<30 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in gall.factor()[1]],flush=True);Znum=2*B*B*cc*cc*kk*kk+2*A*B*cc*cc+(B*cc-A)*A*t
 out={'domain':'properV0,r=B/A withAunitderivedfromA_Bgcd1ONV0,all194/195gatesretained,Nnotunit,physicaln=(AN-Bc)/A','fresh_full_N_shift':shiftrecords,'all_N_shift_and_inverse_coefficients_exact':True,'actual_r_image':b.encode(delta),'actual_n_image':b.encode(b.norm(nnum,A)),'actual_M_image':b.encode(b.norm(Mnum,A)),'working_units_factorizations':factors,'records':records,'actual_gcd_first_two_text':str(g),'actual_gcd_three_text':str(gall),'actual_Z_numerator_text':str(Znum),'all_r_synthetic_and_unit_coefficients_exact':True,'phase_native_products':a.products,'phase_native_max_degrees':a.maxdegrees,'native_products':b.products,'native_max_degrees':b.maxdegrees,'native_max_coefficient_bits':b.maxbits};print('PASS_PROPER_V_ZERO_N_SMALL_SOURCE',b.products,b.maxdegrees,b.maxbits,time.monotonic()-st,flush=True)

 return finish(out,b,st)

def candidate_polynomials(fresh):
 texts=[r['actual_normalized_source_text']for r in fresh['records']]
 assert len(texts)==16
 return {'source_texts':texts[:-1],'actual_P_unit_target_text':texts[-1]}

def reduced_P(fresh):
 st=time.monotonic();signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c','k'));N,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;units=[]
 for rec in fresh['working_units_factorizations']:
  for text,e in rec['factorization']:
   f=fmpq_mpoly(text,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 a.units=units;x=candidate_polynomials(fresh);T=a.bound(fmpq_mpoly(x['actual_P_unit_target_text'],a.C));Q=a.bound(fmpq_mpoly(x['source_texts'][5],a.C));ratio=T.leading_coefficient()/Q.leading_coefficient();R=a.bound(T-a.pmul(a.C.constant(ratio),Q));scalar,ff=R.factor();dependent=[f for f,e in ff if f.degrees()[0]>0];assert len(dependent)==1;H=dependent[0];factor=a.C.constant(scalar)
 for f,e in ff:
  if f==H:assert e==1;continue
  for j in range(e):factor=a.pmul(factor,f)
 assert R==a.pmul(factor,H);a.unit(factor);assert H.degrees()[0]==3 and len(H.to_dict())==377
 x.update(actual_old_P_target_text=str(T),actual_P_unit_target_text=str(H),actual_subtracted_Q_index=5,actual_Q_weight_numeric=str(ratio),actual_P_difference_factor_text=str(factor),all_actual_P_minus_Q_factor_coefficients_exact=True)
 return finish(x,a,st)

def third_source(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c'));N,c=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0,0];a.units=[c,c-1,37*c+12,12*N-37*c,12*N-37*c-12,12*N-37*c+12,12*N-37*c-36,12*N+29*c];oldctx=fmpq_mpoly_ctx.get(('N','c','k'));kk=oldctx.gen(2);modulus=kk-fmpq(1,3);x=fresh;texts=x['source_texts']+[x['actual_P_unit_target_text']];polys=[];records=[]
 for idx,text in enumerate(texts):
  p=fmpq_mpoly(text,oldctx);quot,rem=divmod(p,modulus);assert p==quot*modulus+rem;assert all(not m[2]for m in rem.to_dict());v=a.bound(a.C.from_dict({m[:2]:q for m,q in rem.to_dict().items()}));U=a.o;normalized=v
  if v:
   for f in a.units:
    while not normalized.is_constant()and not normalized%f:normalized=normalized//f;U=a.pmul(U,f)
   a.unit(U);assert a.pmul(U,normalized)==v;scalar=normalized.leading_coefficient();normalized=a.bound(normalized/scalar);U=U*scalar
  else:scalar=fmpq(1)
  assert a.pmul(U,normalized)==v;polys.append(str(normalized));records.append({'index':idx,'actual_old_polynomial_text':text,'minpoly_division_quotient_text':str(quot),'actual_unit_multiplier':str(U)});print('V0_K_THIRD_SOURCE',idx,normalized.degrees(),len(normalized.to_dict()),flush=True)
 D=a.o
 for f in a.units:D=a.pmul(D,f)
 a.unit(D);target=fmpq_mpoly(polys[-1],a.C);out={'domain':'properV0,k=1/3,r=37/12,allN/cclosedvalues,physicaln=N-37c/12,M=5(12N+29c)/54','source_texts':polys[:-1],'actual_P_unit_target_text':polys[-1],'unit_D_text':str(D),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_V0_K_ONE_THIRD_ALL_CLOSED_SOURCE',a.products,a.maxdegrees,a.maxbits,'Ptarget',target.factor(),time.monotonic()-st,flush=True)

 kval=fmpq(1,3);rval=fmpq(37,12);AA=(kval*kval-1)*(kval**3-kval*kval+3*kval-1);BB=kval**6+kval**5+4*kval**4+4*kval**3+3*kval*kval-kval
 assert AA and BB/AA==rval
 actual_n=a.poly(N-rval*c);actual_M=a.poly((kval*kval+1)*(N+2*rval*c)-2*c*(rval-1));assert actual_M==a.poly(fmpq(5,54)*(12*N+29*c))
 for value in(actual_n,a.sub(actual_n,a.O),a.add(actual_n,a.O),a.sub(actual_n,a.poly(3*a.o)),actual_M):a.unit(value[0]);a.unit(value[1])
 out.update(all_source_and_physical_r_n_M_maps_exact=True)
 return finish(out,a,st)

def D3_source(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c','k'));N,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;q=k**3+k*k+k+3;assert q.factor()[1]==[(q,1)];kv=fmpq_poly([0,1]);qu=kv**3+kv*kv+kv+3;Au=(kv*kv-1)*(kv**3-kv*kv+3*kv-1);Bu=kv**6+kv**5+4*kv**4+4*kv**3+3*kv*kv-kv;g,s,t=Au.xgcd(qu);assert g==1;Ainv=a.C.from_dict({(0,0,i):v for i,v in enumerate(s.coeffs())});A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k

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
 out={'minpoly':str(q),'degree':3,'actual_r_text':str(r),'actual_n_text':str(n),'actual_M_text':str(M),'actual_working_unit_texts':list(map(str,units)),'source_texts':source[:-1],'actual_P_unit_target_text':source[-1],'unit_D_text':str(D),'records':records,'all_source_minpoly_and_physical_maps_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_V0_D3_CLOSED_ALL_CONJUGATE_SOURCE',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def monic_frames(fresh):
 st=time.monotonic();signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c','k'));N,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;units=[]
 for rec in fresh['working_units_factorizations']:
  for text,e in rec['factorization']:
   f=fmpq_mpoly(text,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 D3=k**3+k*k+k+3;third=3*k-1;a.units=units+[D3,third];x=candidate_polynomials(fresh);Q0=a.bound(fmpq_mpoly(x['source_texts'][0],a.C));Q1=a.bound(fmpq_mpoly(x['source_texts'][1],a.C));Q4=a.bound(fmpq_mpoly(x['source_texts'][11],a.C))
 def co(p,slot,degree):return a.bound(a.C.from_dict({tuple(0 if j==slot else m[j]for j in range(3)):v for m,v in p.to_dict().items()if m[slot]==degree}))
 G=co(Q0,0,2);F=co(Q1,0,3);assert G.degrees()[1]==F.degrees()[1]==1;g1,g0=co(G,1,1),co(G,1,0);f1,f0=co(F,1,1),co(F,1,0);delta=a.bound(a.pmul(g1,f0)-a.pmul(g0,f1));assert not any(m[0]or m[1]for m in delta.to_dict());a.unit(delta)
 w0=a.norm(-f1,delta);w1=a.norm(g1,delta);assert a.add(a.mul(w0,a.poly(G)),a.mul(w1,a.poly(F)))==a.O
 H=a.add(a.mul(w0,a.poly(a.pmul(N,Q0))),a.mul(w1,a.poly(Q1)));assert H[0].degrees()[0]==3
 hc=[a.norm(co(H[0],0,j),H[1])for j in range(4)];assert hc[3]==a.O
 assert a.total(a.mul(v,a.poly(N**j))for j,v in enumerate(hc))==H
 leading4=co(Q4,0,4);a.unit(leading4);quartic=a.norm(Q4,leading4);qc=[a.norm(co(quartic[0],0,j),quartic[1])for j in range(5)];assert qc[4]==a.O
 for v in hc+qc+[w0,w1]:
  assert all(not m[0]and not m[1]for m in v[1].to_dict());a.unit(v[1])
 out={'actual_N2_and_N3_leading_coefficients':[str(G),str(F)],'actual_c_linear_leading_Bezout_determinant_text':str(delta),'actual_positive_monic_N3_weights':[a.encode(w0),a.encode(w1)],'actual_monic_N3_coefficients':list(map(a.encode,hc)),'actual_N4_workingunit_leading_coefficient_text':str(leading4),'actual_monic_N4_coefficients':list(map(a.encode,qc)),'all_leading_Bezout_and_monic_polynomial_coefficients_exact':True,'all_coefficient_denominators_declared_V_zero_units':True,'scope':'RemainingproperV0ASafterbothclosedκgates. GlobalmonicN3necessary,ALLc/κwithphysicalunits; noGc/Fcleadingc-factorinverted. <=3Nroots perc/κ, <=6normalizedphysicalphase/parametercandidatesincludingbothuroots perNaksign,notisoclasses.'}
 return finish(out,a,st)
