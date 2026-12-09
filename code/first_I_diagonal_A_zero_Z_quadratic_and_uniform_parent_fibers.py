"""Actual Z-zero quadratic patches and all-parent uniform cubic fiber bound."""
import json,time,resource,signal
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def Z_quadratic_patch(fresh):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','p','k'));N,p,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;t=k*k+1;A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;D=t*(1-p)-2*p*p*k*k;VZ=a.bound(2*A*p*p-a.pmul(B,D));units=[]
 for rec in fresh['working_units_factorizations']:
  for text,e in rec['factorization']:
   f=fmpq_mpoly(text,a.C);f=f/f.leading_coefficient()
   if f not in units:units.append(f)
 scalar,ff=VZ.factor();back=a.C.constant(scalar)
 for f,e in ff:
  for j in range(e):back=a.pmul(back,f)
  fm=f/f.leading_coefficient()
  if fm not in units:units.append(fm)
 assert back==VZ;a.units=units;Q=a.bound(fmpq_mpoly(fresh['source_texts'][0],a.C));assert Q.degrees()[0]==2
 lc=a.C.from_dict({(0,m[1],m[2]):v for m,v in Q.to_dict().items()if m[0]==2});assert a.pmul(t,lc)==a.pmul(p**3,VZ);a.unit(lc);H=a.norm(Q,lc);co=[a.norm(a.C.from_dict({(0,m[1],m[2]):v for m,v in H[0].to_dict().items()if m[0]==j}),H[1])for j in range(3)];assert co[2]==a.O;assert a.total(a.mul(v,a.poly(N**j))for j,v in enumerate(co))==H
 for num,den in co:a.unit(den)
 rr=a.norm(2*p*p,D);assert a.sub(a.mul(a.poly(A),rr),a.poly(B))==a.norm(VZ,D)
 # On VZ=0, A/B gcd and physical r unit derive A,B units; the two rational c-images agree modulo VZ.
 cZ=a.norm(D,2*p);cV=a.norm(A*p,B);difference=a.sub(cZ,cV);w=a.norm(-a.o,2*p*B);assert difference==a.mul(w,a.poly(VZ))
 out={'all_LC_VZ_and_monic_and_overlap_coefficients_exact':True,'actual_Z_D_text':str(D),'actual_VZ_numerator_text':str(VZ),'actual_Q0_N2_leading_coefficient_text':str(lc),'actual_monic_N2_coefficients':list(map(a.encode,co)),'actual_monic_N2_value':a.encode(H),'actual_overlap_c_difference_weight':a.encode(w),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_Z0_V_UNIT_MONIC_QUADRATIC_AND_ALL_CLOSED_OVERLAP',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 return finish(out,a,st)

def retained_cubic_and_Cu_phase(cu,proper):
 st=time.monotonic();signal.alarm(120);records=[]
 for tag,names in [('proper',('n','r','c','k')),('Cu',('n','r','k'))]:
  a=Arithmetic();a.C=fmpq_mpoly_ctx.get(names);gens=a.C.gens();n,r,k=gens[0],gens[1],gens[-1];a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*len(names);t=k*k+1;A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;V=A*r-B;a.units=[r,k,k-1,k+1,t,V]
  if tag=='proper':
   x=proper['fresh_actual_cubic_leading_and_monic_source'];Q=a.bound(fmpq_mpoly(x['actual_H3_text'],a.C));expected=-2*r*r*t*t*V
  else:
   x=cu['fresh_parameter_only_norm_and_minors'];Q=a.bound(fmpq_mpoly(x['actual_parameter_necessary_source_texts'][0],a.C));expected=fmpq(1,4)*r*r*t*t*V
  assert Q.degrees()[0]==3
  def coefficient(j):return a.bound(a.C.from_dict({(0,)+mo[1:]:v for mo,v in Q.to_dict().items()if mo[0]==j}))
  lc=coefficient(3);assert lc==a.bound(expected);a.unit(lc);monic=[a.norm(coefficient(j),lc)for j in range(4)];assert monic[3]==a.O;assert a.total(a.mul(v,a.poly(n**j))for j,v in enumerate(monic))==a.norm(Q,lc)
  for num,den in monic:a.unit(den)
  record={'tag':tag,'actual_V_text':str(V),'actual_n3_leading_coefficient_text':str(lc),'actual_monic_n3_coefficients':list(map(a.encode,monic)),'all_leading_and_monic_coefficients_exact':True}
  if tag=='Cu':
   M=t*(n+3*r)-2*(r-1);a.units.append(M);beta=a.decode(x['actual_base_linear_coefficients'][1]);assert beta==a.poly(fmpq(-1,2)*r*M);a.unit(beta[0]);a.unit(beta[1]);record.update(actual_z_linear_coefficient=a.encode(beta),actual_Cu_M_text=str(M),all_Cu_phase_uniqueness_workingunit_coefficients_exact=True)
  record.update(native_products=a.products,native_max_degrees=a.maxdegrees,native_max_coefficient_bits=a.maxbits);records.append(record)
 return {'all_open_V_actual_cubics_and_Cu_phase_coefficients_exact':True,'records':records,'seconds':time.monotonic()-st}
