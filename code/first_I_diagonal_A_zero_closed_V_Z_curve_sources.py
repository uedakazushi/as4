"""All-closed rational V/Z sources prove the entire A0 necessary locus is a curve."""
import json,resource,signal,time,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def Z_zero_source(retained):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','p','k'));N,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;t=k*k+1;qminus=k*k-2*k-1;D=t*(1-p)-2*p*p*k*k;rr=a.norm(2*p*p,D);cc=a.norm(D,2*p);nn=a.poly(N-p);KK=2*p*p*k-D*(k*k+k+1);LL=p*N-p+1;units_raw=[N-p,N-p-1,N-p+1,N-p-3,p,p+1,D,D-2*p,2*p*p-D,2*p*p+D,k,k-1,k+1,t,qminus,KK,LL];units=[];factors=[]
 for raw in units_raw:
  scalar,ff=raw.factor();back=a.C.constant(scalar)
  for f,e in ff:
   for j in range(e):back=a.pmul(back,f)
   f=f/f.leading_coefficient()
   if all(f!=old for old in units):units.append(f)
  assert back==raw;factors.append({'raw_unit_text':str(raw),'factorization':[(str(f),int(e))for f,e in ff]})
 a.units=units
 for raw in units_raw:a.unit(raw)
 assert a.mul(rr,cc)==a.poly(p)
 R2=a.mul(rr,rr);C2=a.mul(cc,cc);Z=a.total([a.mul(a.poly(2*k*k),a.mul(R2,C2)),a.mul(a.poly(2*a.o),a.mul(rr,C2)),a.mul(a.poly(t),a.sub(a.mul(rr,cc),a.O))]);assert Z==a.Z
 M=a.sub(a.mul(a.poly(t),a.add(nn,a.poly(3*p))),a.mul(a.poly(2*a.o),a.mul(cc,a.sub(rr,a.O))));assert M==a.norm(t*LL,p)
 oldctx=fmpq_mpoly_ctx.get(('n','r','c','k'));x=retained;mu=x['fresh_M_unit_phase_and_original_parameter_necessities'];lin=x['fresh_smaller_parameter_necessities_and_actual_P_unit_target'];inputs=[mu['necessary_scalar_texts'][4]]+lin['necessary_scalar_texts']+[lin['actual_P_unit_target_text']];records=[];polys=[]
 for idx,text in enumerate(inputs):
  raw=fmpq_mpoly(text,oldctx);terms=raw.to_dict();eD=max([0]+[int(m[1])-int(m[2])for m in terms]);ep=max([0]+[int(m[2])-2*int(m[1])for m in terms]);groups={}
  for m,v in terms.items():
   na,rb,ch,kd=map(int,m);s=ch-rb+eD;two=fmpq(2**(rb-ch))if rb>=ch else fmpq(1,2**(ch-rb));group=groups.setdefault(s,{})
   for j in range(na+1):at=(j,2*rb-ch+ep+na-j,kd);assert at[1]>=0;group[at]=group.get(at,fmpq(0))+v*two*math.comb(na,j)*(-1)**(na-j)
  powers=[a.o]
  for h in range(max([0]+list(groups))):powers.append(a.pmul(powers[-1],D))
  num=a.z
  for power,dd in groups.items():num=a.bound(num+a.pmul(a.bound(a.C.from_dict(dd)),powers[power]))
  den=a.pmul(p**ep,D**eD);a.unit(den);value=a.norm(num,den);U=a.o;poly=value[0]
  if poly:
   for f in a.units:
    while not poly.is_constant()and not poly%f:poly=poly//f;U=a.pmul(U,f)
  scale=a.norm(value[1],U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(value,scale)==a.poly(poly);polys.append(str(poly));records.append({'index':idx,'actual_old_polynomial_text':text,'D_den_power':eD,'p_den_power':ep,'actual_unit_scale':a.encode(scale)});print('Z0_P_N_SOURCE',idx,poly.degrees(),len(poly.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 unitproduct=a.o
 for raw in units_raw:unitproduct=a.pmul(unitproduct,raw)
 a.unit(unitproduct);out={'domain':'properZ0,all194gatesandEunit195retained,p=rc,N=n+p,NNOTunit,D=t(1-p)-2p2k2unit;no p-1inverse','actual_r_image':a.encode(rr),'actual_c_image':a.encode(cc),'actual_n_image':a.encode(nn),'actual_M_image':a.encode(M),'all_Z_zero_and_p_and_M_parameter_identities_exact':True,'working_units_factorizations':factors,'source_texts':polys[:-1],'actual_P_unit_target_text':polys[-1],'unit_D_text':str(unitproduct),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_Z_ZERO_P_N_SOURCE',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 Q0=a.bound(fmpq_mpoly(polys[0],a.C));Q1=a.bound(fmpq_mpoly(polys[1],a.C));assert Q0 and Q1 and Q0.degrees()[0]==Q1.degrees()[0]==2
 common=a.bound(Q0.gcd(Q1));assert common==a.o
 lc=[]
 for Q in(Q0,Q1):lc.append(a.bound(a.C.from_dict({(0,)+m[1:]:v for m,v in Q.to_dict().items()if m[0]==2})))
 linear=a.bound(a.pmul(lc[1],Q0)-a.pmul(lc[0],Q1));assert linear.degrees()[0]==1
 coef=[a.bound(a.C.from_dict({(0,)+m[1:]:v for m,v in linear.to_dict().items()if m[0]==j}))for j in(0,1)]
 G=a.bound(coef[0].gcd(coef[1]));a.unit(G);primitive=a.bound(linear//G);assert linear==a.pmul(G,primitive);assert primitive.gcd(Q0)==a.o
 for v in lc:a.bound(v)
 out.update(actual_two_quadratic_necessity_indices=[0,1],actual_two_quadratic_gcd_text=str(common),actual_N_linear_necessary_polynomial_text=str(primitive),actual_linear_removed_workingunit_text=str(G),all_quadratic_pseudo_combination_and_unit_coefficients_exact=True,all_char_zero_coprimeness_exact=True,normalized_necessary_dimension_upper_bound=1,dimension_scope='ENTIREproperZ0,includingV0/ALLcoefficientvalues,notonlyF13open. NNOTunit,p-1NOTinverted.')
 return finish(out,a,st)

def V_zero_source(retained):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','r','c','k'));N,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;oldctx=fmpq_mpoly_ctx.get(('n','r','c','k'));x=retained;mu=x['fresh_M_unit_phase_and_original_parameter_necessities'];lin=x['fresh_smaller_parameter_necessities_and_actual_P_unit_target'];inputs=[mu['necessary_scalar_texts'][4]]+lin['necessary_scalar_texts']+[lin['actual_P_unit_target_text']]
 def shift(p,image):
  degree=max([0]+[int(m[0])for m in p.to_dict()]);v=a.z
  for j in range(degree,-1,-1):v=a.bound(a.pmul(v,image)+a.C.from_dict({(0,)+m[1:]:q for m,q in p.to_dict().items()if m[0]==j}))
  return v
 chosen=[0,1,11,15];shifted=[];shiftrecords=[]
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

 assert g==b.o and gall==b.o
 actual_n=b.norm(nnum,A)
 assert b.sub(b.mul(b.poly(A),delta),b.poly(B))==b.Z
 assert b.sub(b.mul(delta,b.poly(kk)),b.poly(kk*kk+kk+1))==b.norm(Knum,A)
 actual_M=b.sub(b.mul(b.poly(t),b.add(actual_n,b.mul(b.poly(3*cc),delta))),b.mul(b.poly(2*cc),b.sub(delta,b.O)))
 assert actual_M==b.norm(Mnum,A)
 assert b.add(b.mul(delta,b.poly(cc)),b.O)==b.norm(B*cc+A,A)
 for value in(actual_n,b.sub(actual_n,b.O),b.add(actual_n,b.O),b.sub(actual_n,b.poly(3*b.o)),actual_M,delta,b.sub(delta,b.O),b.add(delta,b.O)):
  b.unit(value[0]);b.unit(value[1])
 out.update(all_V_zero_and_physical_n_boundary_M_K_E_images_exact=True,all_char_zero_coprimeness_exact=True,normalized_necessary_dimension_upper_bound=1,dimension_scope='ENTIREproperV0/ALLcoefficientvalues;AunitderivedONV0fromgcdA_B1,notgloballyassumed.',phase_native_max_coefficient_bits=a.maxbits)
 return finish(out,b,st)
