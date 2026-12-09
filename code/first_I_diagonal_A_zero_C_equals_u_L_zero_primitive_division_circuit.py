"""Native bounded positive circuit with primitive intermediate normalization.
Do not parse the rejected 95k-bit composed target lift. Verify original
H traces, remove numerical contents, then use <=435 direct dp division
steps of degree<=28 to construct a fresh exact target representation.
"""
import json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
INPUT='research_inputs/first_I_diagonal_C_equals_u_L_zero_bounded_primitive_division_circuit.json.gz'

def run(data=None,fresh=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));data=archive(INPUT)if data is None else data
 if fresh is None:fresh=json.load(open(ROOT/'work/A_zero_C_equals_u_L_zero_one_beta_source.json'))['actual_primitive_scalar_source_texts']
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('r','k'));r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0,0];a.units=[r,r-1,r+1,r*r-r+1,r*r+1,k,k-1,k+1,r*k-k*k-k-1,r-2*k-1,r-3*k-2];parse=lambda t:a.poly(a.bound(fmpq_mpoly(t,a.C)));I=list(map(parse,data['source_texts']));assert len(I)==15 and I==[parse(fresh[i])for i in data['source_indices']];assert data['source_indices']==[i for i,t in enumerate(fresh)if t!='0'];verified=[];basis=[];contents=[];integer_products=0;integer_maxbits=0
 def integer_bound(v):
  nonlocal integer_maxbits
  integer_maxbits=max(integer_maxbits,abs(v).bit_length());assert integer_maxbits<=40000;return v
 def lead(p):
  dd=p.to_dict();m=max(dd,key=lambda m:(sum(m),m[0]));return m,dd[m]
 for rec in data['active_nodes']:
  signal.alarm(120);idx=rec['index'];P=parse(rec['polynomial']);W=list(map(parse,rec['positive_source_weights']));assert len(W)==15;assert a.total(a.mul(w,p)for w,p in zip(W,I))==P,('POSITIVE_INTERMEDIATE',idx);lcden=1
  for c in P[0].to_dict().values():d=int(c.denominator);lcden=integer_bound((lcden//math.gcd(lcden,d))*d);integer_products+=1
  content=0
  for c in P[0].to_dict().values():num=integer_bound(int(c.numerator)*(lcden//int(c.denominator)));integer_products+=1;content=math.gcd(content,num)
  assert content;scale=fmpq(content,lcden);primitive=a.mul(P,a.poly(a.C.constant(1/scale)));assert a.mul(primitive,a.poly(a.C.constant(scale)))==P;assert all(c.denominator==1 for c in primitive[0].to_dict().values());basis.append(primitive[0]);contents.append(scale);verified.append({'index':idx,'actual_raw_intermediate':a.encode(P),'actual_source_positive_weights':list(map(a.encode,W)),'actual_numerical_content':str(scale),'actual_primitive_intermediate':a.encode(primitive),'all_source_and_normalization_coefficients_exact':True});print('PASS_L_ZERO_PRIMITIVE_CIRCUIT_NODE',idx,'primitive_bits',max(abs(int(c.numerator)).bit_length()for c in primitive[0].to_dict().values()),'products',a.products,flush=True)
 signal.alarm(120);D=a.o
 for f in a.units:D=a.pmul(D,f)
 a.unit(D);target=a.pmul(D,D);degree=int(max(sum(m)for m in target.to_dict()));assert degree<=28;maxsteps=int((degree+1)*(degree+2)//2);assert maxsteps<=435;remainder=target;quotients=[a.z for p in basis];leads=[lead(p)for p in basis];cost=[sum(abs(int(c.numerator)).bit_length()for c in p.to_dict().values())for p in basis];steps=0
 while remainder:
  assert steps<maxsteps;mon,c=lead(remainder);choices=[i for i,(m,d)in enumerate(leads)if all(x>=y for x,y in zip(mon,m))];assert choices,('NATIVE_DIVISION_HAS_NONZERO_REMAINDER',mon);i=min(choices,key=lambda i:(cost[i],i));m,d=leads[i];q=a.bound(a.C.from_dict({tuple(x-y for x,y in zip(mon,m)):c/d}));quotients[i]=a.bound(quotients[i]+q);remainder=a.bound(remainder-a.pmul(q,basis[i]));assert not remainder or (sum(lead(remainder)[0]),lead(remainder)[0][0])<(sum(mon),mon[0]);steps+=1
 total=a.z
 for q,p in zip(quotients,basis):total=a.bound(total+a.pmul(q,p))
 assert total==target,'ALL_R_K_TARGET_COEFFICIENTS';assert a.products+integer_products<=1000000;signal.alarm(0);assert time.monotonic()-st<600;out={'status':'ALL_CLOSED_L_ZERO_AS_EXCLUSION_BY_BOUNDED_PRIMITIVE_POSITIVE_DIVISION_CIRCUIT','actual_verified_positive_intermediates':verified,'actual_native_target_quotients':[a.encode(a.poly(q))for q in quotients],'actual_target_workingunit_D':a.encode(a.poly(D)),'actual_target_D_square':a.encode(a.poly(target)),'all_r_k_coefficients_exact':True,'direct_dp_division_steps':steps,'a_priori_max_division_steps':maxsteps,'native_polynomial_products':a.products,'native_integer_products':integer_products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'native_integer_max_bits':integer_maxbits,'no_parameter_poles':True,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_C_equals_u_L_zero_primitive_division_circuit.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_CLOSED_L_ZERO_BOUNDED_PRIMITIVE_CIRCUIT',steps,a.products,integer_products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
