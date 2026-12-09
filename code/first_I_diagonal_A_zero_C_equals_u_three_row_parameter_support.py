"""Three actual cubic remainders: unexpanded determinant support of AS.

All coefficient identities and the exact nonzero point determinant are
replayed.  No expanded symbolic determinant is asserted to be computed.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def setup(names):
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(names);a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*len(names);return a

def run(fresh=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=setup(('r','k'));r,k=a.C.gens();t=k*k+1;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;A=k**5-k**4+2*k**3-3*k+1;B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;V=A*r-B;a.units=[r,r-1,r+1,k,k-1,k+1,t,V,K,J,H]
 if fresh is None:fresh=json.load(open(ROOT/'work/A_zero_C_equals_u_parameter_norm_and_minors.json'))
 old=fmpq_mpoly_ctx.get(('n','r','k'))
 def coefficients(text):
  p=fmpq_mpoly(text,old);return [a.poly(a.C.from_dict({m[1:]:v for m,v in p.to_dict().items()if m[0]==i}))for i in range(max(0,int(p.degrees()[0]))+1)]
 N=coefficients(fresh['actual_parameter_necessary_source_texts'][0]);assert len(N)==4 and N[3]==a.poly(r*r*t*t*V/4);a.unit(N[3][0]);q=[a.mul(v,a.inv(N[3]))for v in N];assert q[3]==a.O
 def conv(P,Q):
  out=[a.Z for _ in range(len(P)+len(Q)-1)]
  for i,p in enumerate(P):
   for j,v in enumerate(Q):out[i+j]=a.add(out[i+j],a.mul(p,v))
  return out
 def reduce(values):
  vals=list(values);quot=[a.Z for _ in range(max(0,len(vals)-3))]
  for i in range(len(vals)-1,2,-1):
   v=vals[i];quot[i-3]=v
   for j in range(3):vals[i-3+j]=a.sub(vals[i-3+j],a.mul(v,q[j]))
   vals[i]=a.Z
  rem=vals[:3]+[a.Z]*max(0,3-len(vals));back=conv(q,quot)
  for j,v in enumerate(rem):back[j]=a.add(back[j],v)
  assert back==values,'FULL_ACTUAL_CUBIC_DIVISION_MULTIPLYBACK';return rem,quot
 def normalize(row):
  den=a.o
  for p,d in row:a.unit(d);den=a.pmul(den,d//den.gcd(d))
  pp=[a.pmul(p,den//d)for p,d in row];G=a.z
  for p in pp:G=G.gcd(p)
  unit=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;unit=a.pmul(unit,f)
  scale=a.norm(den,unit);a.unit(scale[0]);a.unit(scale[1]);ans=[p//unit for p in pp]
  for v,p in zip(row,ans):assert a.mul(v,scale)==a.poly(p)
  return ans,scale
 matrix=[];records=[]
 for idx in(13,12,8):
  vals=coefficients(fresh['actual_parameter_necessary_source_texts'][idx]);rem,quot=reduce(vals);row,scale=normalize(rem);matrix.append(row);records.append({'parameter_source_index':idx,'actual_original_n_coefficients':list(map(a.encode,vals)),'actual_monic_cubic_division_quotient':list(map(a.encode,quot)),'actual_raw_three_remainder_coefficients':list(map(a.encode,rem)),'actual_row_workingunit_scale':a.encode(scale)})
 scalar_products=0;scalar_bits=0
 def sbound(v):
  nonlocal scalar_bits
  scalar_bits=max(scalar_bits,abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length());assert scalar_bits<=40000;return v
 def smul(v,w):
  nonlocal scalar_products
  scalar_products+=1;assert scalar_products+a.products<=1000000;return sbound(v*w)
 def evaluate(p):
  out=fmpq(0);powers=[fmpq(1)]
  for j in range(100):powers.append(smul(powers[-1],fmpq(2)))
  for m,v in p.to_dict().items():out=sbound(out+smul(smul(v,powers[m[0]]),powers[m[1]]))
  return out
 point=[[evaluate(v)for v in row]for row in matrix];det=fmpq(0)
 for perm in itertools.permutations(range(3)):
  term=fmpq(1)
  for i in range(3):term=smul(term,point[i][perm[i]])
  inv=sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));det=sbound(det+(-term if inv%2 else term))
 assert det==fmpq('-1120973741074936053626503605113585664000000')and det
 for f in a.units:assert evaluate(f),'POINT_MUST_BELONG_TO_DECLARED_OPEN_WORKING_RING'
 open_result={'actual_norm_cubic_monic_coefficients':list(map(a.encode,q)),'actual_norm_cubic_leading_unit':a.encode(N[3]),'actual_selected_source_records':records,'actual_polynomial_three_by_three_parameter_matrix':[[str(v)for v in row]for row in matrix],'actual_unexpanded_determinant_definition':'Delta(r,k)=det(actual_polynomial_three_by_three_parameter_matrix);notexpanded','actual_nonzero_point_r_k':[2,2],'actual_evaluated_matrix':[[str(v)for v in row]for row in point],'actual_nonzero_point_determinant':str(det),'all_actual_cubic_quotient_and_unit_normalization_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'native_point_products':scalar_products,'native_point_max_coefficient_bits':scalar_bits}
 signal.alarm(120);b=setup(('n','r','k'));n,r,k=b.C.gens();c=k**3-k*k+3*k-1;A=k**5-k**4+2*k**3-3*k+1;B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;t=k*k+1;assert b.pmul(k*k-1,c)==A
 derived=[k,k-1,k+1,c,t,A,B,B-A,B+A,B*k-A*(k*k+k+1),B-A*(2*k+1),B-A*(3*k+2)];b.units=[];factor_records=[]
 for f in derived:
  co,fs=f.factor();back=b.C.constant(co)
  for g,e in fs:
   for h in range(e):back=b.pmul(back,g)
   if g not in b.units:b.units.append(g)
  assert back==f;factor_records.append({'derived_unit_numerator':str(f),'verified_factors':[[str(g),int(e)]for g,e in fs]})
 R=b.norm(B,A)
 def closed_map(text):
  NN=fmpq_mpoly(text,b.C);d=int(NN.degrees()[1]);coeff=[b.poly(b.C.from_dict({(m[0],0,m[2]):v for m,v in NN.to_dict().items()if m[1]==i}))for i in range(d+1)];acc=coeff[d];qq=[b.Z for _ in range(d)]
  for i in range(d-1,-1,-1):qq[i]=acc;acc=b.add(b.mul(acc,R),coeff[i])
  Q=b.total(b.mul(v,b.poly(r**i))for i,v in enumerate(qq));assert b.add(b.mul(b.sub(b.poly(r),R),Q),acc)==b.poly(NN),'FULL_V_ZERO_SYNTHETIC_DIVISION_MULTIPLYBACK';b.unit(acc[1]);poly=acc[0];assert all(m[1]==0 for m in poly.to_dict());coefs=[b.C.from_dict({(0,0,m[2]):v for m,v in poly.to_dict().items()if m[0]==i})for i in range(max(0,int(poly.degrees()[0]))+1)];content=b.z
  for v in coefs:content=content.gcd(v)
  b.unit(content);primitive=b.bound(poly//content);scale=b.norm(acc[1],content);assert b.mul(acc,scale)==b.poly(primitive);return primitive,{'actual_norm_synthetic_r_division_quotient':b.encode(Q),'actual_raw_closed_image':b.encode(acc),'actual_coefficient_content_unit':b.encode(b.poly(content)),'actual_unit_normalization':b.encode(scale)}
 PN,nrec=closed_map(fresh['actual_parameter_necessary_source_texts'][0]);PQ,qrec=closed_map(fresh['actual_parameter_necessary_source_texts'][13]);assert PN.degrees()[0]==2 and PQ.degrees()[0]==5
 def coefficients_n(p):return [b.C.from_dict({(0,0,m[2]):v for m,v in p.to_dict().items()if m[0]==i})for i in range(int(p.degrees()[0])+1)]
 nc=coefficients_n(PN);qc=coefficients_n(PQ)
 def univ(p):return fmpq_poly([p.to_dict().get((0,0,j),fmpq(0))for j in range(max(0,int(p.degrees()[2]))+1)])
 gcd=fmpq_poly([0]);ww=[]
 for co in nc:
  gcd,uu,vv=gcd.xgcd(univ(co));ww=[uu*w for w in ww]+[vv]
 assert gcd==fmpq_poly([1]);weights=[b.bound(b.C.from_dict({(0,0,j):v for j,v in enumerate(w.coeffs())if v}))for w in ww];assert b.bound(sum((b.pmul(w,p)for w,p in zip(weights,nc)),b.z))==b.o,'ALL_CLOSED_COEFFICIENT_PRIMITIVITY_POSITIVE_BEZOUT'
 def point_k(p):
  val=fmpq(0)
  for m,v in p.to_dict().items():
   assert m[0]==m[1]==0;power=fmpq(1)
   for j in range(m[2]):power=smul(power,fmpq(2))
   val=sbound(val+smul(v,power))
  return val
 an=list(reversed([point_k(p)for p in nc]));aq=list(reversed([point_k(p)for p in qc]));assert an[0]and aq[0];syl=[[fmpq(0)for _ in range(7)]for _ in range(7)]
 for i in range(5):
  for j,v in enumerate(an):syl[i][i+j]=v
 for i in range(2):
  for j,v in enumerate(aq):syl[5+i][i+j]=v
 mat=[list(row)for row in syl];res=fmpq(1)
 for j in range(7):
  piv=next((i for i in range(j,7)if mat[i][j]),None);assert piv is not None,'SYLVESTER_FIXTURE_MUST_BE_INVERTIBLE'
  if piv!=j:mat[piv],mat[j]=mat[j],mat[piv];res=-res
  pivot=mat[j][j];res=smul(res,pivot)
  for i in range(j+1,7):
   factor=sbound(mat[i][j]/pivot)
   for h in range(j,7):mat[i][h]=sbound(mat[i][h]-smul(factor,mat[j][h]))
 assert res
 degN=int(PN.degrees()[2]);degQ=int(PQ.degrees()[2]);resbound=5*degN+2*degQ;assert resbound==262
 closed_result={'actual_A_equals_k_square_minus_one_times_c':True,'actual_r_from_k_on_V_zero':b.encode(R),'actual_derived_coefficient_unit_factorizations':factor_records,'actual_closed_norm_record':nrec,'actual_closed_minor13_record':qrec,'actual_primitive_closed_norm':b.encode(b.poly(PN)),'actual_primitive_closed_minor13':b.encode(b.poly(PQ)),'actual_closed_norm_coefficient_primitivity_Bezout_weights':[str(w)for w in weights],'actual_nonzero_n_quadratic_leading_coefficient':b.encode(b.poly(nc[2])),'actual_n_degrees':[2,5],'actual_k_degrees':[degN,degQ],'actual_unexpanded_resultant_definition':'Res_n(actual_primitive_closed_norm,actual_primitive_closed_minor13);notexpanded','actual_resultant_degree_upper_bound':resbound,'actual_k2_sylvester_matrix':[[str(v)for v in row]for row in syl],'actual_nonzero_resultant_at_k2':str(res),'all_synthetic_division_content_and_primitivity_coefficients_exact':True,'native_products':b.products,'native_max_degrees':b.maxdegrees,'native_max_coefficient_bits':b.maxbits}
 open_result['native_point_products']=scalar_products;open_result['native_point_max_coefficient_bits']=scalar_bits
 out={'status':'ACTUAL_NONEMPTY_GENERIC_PARAMETER_EXCLUSION_AND_NORMALIZED_NECESSARY_LOCUS_DIMENSION_BOUND_SOURCE_COMPLETE','fresh_open_V_actual_three_row_support':open_result,'fresh_closed_V_actual_finite_resultant_support':closed_result,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_three_row_parameter_support.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_THREE_ROW_PARAMETER_SUPPORT',a.products,a.maxdegrees,a.maxbits,'POINT',scalar_products,scalar_bits,'CLOSED',b.products,b.maxdegrees,b.maxbits,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
