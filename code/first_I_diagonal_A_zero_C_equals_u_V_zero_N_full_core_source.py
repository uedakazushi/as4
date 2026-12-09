"""Allclosed V=0 source in N=n+r, with actual two-stage pullback identities.

Never declare N a unit.  Its inherited unit polynomials are n*A-B and
their physical translates; every new denominator is an AS working unit.
"""
import json,resource,signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run(fresh=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3
 if fresh is None:fresh=json.load(open(ROOT/'work/A_zero_C_equals_u_parameter_norm_and_minors.json'))
 module=json.load(open(ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json'));t=k*k+1;c=k**3-k*k+3*k-1;A=k**5-k**4+2*k**3-3*k+1;B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;Lold=n*r+r*r-r+1;Mold=t*(n+3*r)-2*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,K,J,H,Lold]
 base=list(map(a.decode,fresh['actual_base_linear_coefficients']));PP=list(map(a.decode,module['actual_P_target']));assert base[1]==a.poly(-r*Mold/2);PS=a.decode(fresh['actual_P_elimination_unit_scale']);a.unit(PS[0]);a.unit(PS[1]);rawT=a.sub(a.mul(base[1],PP[0]),a.mul(base[0],PP[1]));T=fmpq_mpoly(fresh['actual_P_elimination_target_text'],a.C);assert a.mul(rawT,PS)==a.poly(T)
 assert a.pmul(k*k-1,c)==A;nv=n*A-B;L=n*B-B+A;M=t*(n*A+2*B)-2*(B-A);work=[k,k-1,k+1,t,c,k*k-2*k-1,k*k+2*k-1,A,B,B-A,B+A,B*k-A*(k*k+k+1),B-A*(2*k+1),B-A*(3*k+2),nv,nv-A,nv+A,nv-3*A,L,M];a.units=[];facts=[]
 for f in work:
  cc,ff=f.factor();back=a.C.constant(cc)
  for g,e in ff:
   for h in range(e):back=a.pmul(back,g)
   if g not in a.units:a.units.append(g)
  assert back==f;facts.append({'derived_AS_unit_numerator':str(f),'actual_factors':[[str(g),int(e)]for g,e in ff]})
 R=a.norm(B,A)
 def synthetic(p):
  d=max(0,int(p.degrees()[1]));co=[a.poly(a.C.from_dict({(m[0],0,m[2]):v for m,v in p.to_dict().items()if m[1]==i}))for i in range(d+1)];acc=co[d];qq=[a.Z for _ in range(d)]
  for i in range(d-1,-1,-1):qq[i]=acc;acc=a.add(a.mul(acc,R),co[i])
  Q=a.total(a.mul(v,a.poly(r**i))for i,v in enumerate(qq));assert a.add(a.mul(a.sub(a.poly(r),R),Q),acc)==a.poly(p),'FULL_R_SYNTHETIC_DIVISION_MULTIPLYBACK';return acc,Q
 # Fresh physical unit images after N=n_old+r and r=B/A.  N itself is absent.
 old_units=[n-r,n-r-1,n-r+1,n-r-3,r,r-1,r+1,K,J,H,n*r-r+1,t*(n+2*r)-2*(r-1)]
 numerators=[nv,nv-A,nv+A,nv-3*A,B,B-A,B+A,B*k-A*(k*k+k+1),B-A*(2*k+1),B-A*(3*k+2),L,M]
 for f,num in zip(old_units,numerators):assert synthetic(f)[0]==a.norm(num,A)
 def shift(p,sgn):
  out=a.z
  for i in range(max(0,int(p.degrees()[0])),-1,-1):out=a.bound(a.pmul(out,n+sgn*r)+a.C.from_dict({(0,)+m[1:]:v for m,v in p.to_dict().items()if m[0]==i}))
  return out
 def pull(original):
  shifted=shift(original,-1);assert shift(shifted,1)==original,'FULL_N_EQUALS_n_PLUS_r_INVERSE_PULLBACK';out,Q=synthetic(shifted);a.unit(out[1]);num,den=out;unit=a.o
  for f in a.units:
   while num and not num.is_constant()and not num%f:num=num//f;unit=a.pmul(unit,f)
  scale=a.norm(den,unit);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(out,scale)==a.poly(num)
  return num,{'actual_original_text':str(original),'actual_N_shifted_text':str(shifted),'actual_r_synthetic_quotient':a.encode(Q),'actual_raw_closed_image':a.encode(out),'actual_workingunit_normalization':a.encode(scale)}
 indices=[0]+list(range(3,15));texts=[];records=[]
 for idx in indices:
  p,rec=pull(fmpq_mpoly(fresh['actual_parameter_necessary_source_texts'][idx],a.C));texts.append(str(p));records.append({'parameter_source_index':idx,**rec})
 PT,PR=pull(T);vectors=[];owners=[]
 for i,text in enumerate(texts):
  p=fmpq_mpoly(text,a.C);d=int(p.degrees()[0]);assert d<=6
  for j in range(7-d):
   vv=[a.C.from_dict({(0,0,m[2]):v for m,v in p.to_dict().items()if m[0]+j==h})for h in range(7)];vectors.append('['+','.join(map(str,vv))+']');owners.append([i,j])
 assert len(vectors)==23 and PT.degrees()[0]<=6;target='['+','.join(str(a.C.from_dict({(0,0,m[2]):v for m,v in PT.to_dict().items()if m[0]==h}))for h in range(7))+']'
 out={'status':'ACTUAL_ALL_CLOSED_V_ZERO_N_EQUALS_n_PLUS_r_CORE_AND_PRINCIPAL_P_SOURCE_COMPLETE','coordinate':'N=n_old+r;physical_n_old=N-B/A;never_Nunit','actual_A_text':str(A),'actual_B_text':str(B),'actual_derived_unit_factorizations':facts,'actual_source_texts':texts,'actual_source_pullback_records':records,'actual_P_target_text':str(PT),'actual_P_target_pullback_record':PR,'actual_Macaulay_source_vector_texts':vectors,'actual_Macaulay_owners':owners,'actual_Macaulay_P_target_vector_text':target,'actual_P_elimination_bridge_all_coefficients_exact':True,'all_N_shift_inverse_r_synthetic_and_unit_coefficients_exact':True,'all_physical_unit_images_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_V_zero_N_full_core_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_V_ZERO_N_FULL_CORE_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
