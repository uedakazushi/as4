"""ClosedK actual Q/P source on C=u, beta nonzero, no root choice.
Set (S,F,G,b)=(s,u*f,g,u), use coefficient parity, then u²=(k²+k+1)/k.
All source clearings use working units; derived k²+1,T units only ON K0.
"""
import itertools,json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.append(k);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_equals_u_positive_three_S_unit_frame.json'));rows=[[a.decode(v)for v in row]for row in x['actual_quadric_rows']];mon2=list(itertools.combinations_with_replacement(range(4),2));mons=[tuple(pair.count(i)for i in range(4))for pair in mon2];b=Arithmetic();b.C=fmpq_mpoly_ctx.get(('n','s','f','g','k'));b.z=b.C.constant(0);b.o=b.C.constant(1);b.Z=(b.z,b.o);b.O=(b.o,b.o);b.maxdegrees=[0]*5;N,S,F,G,K=b.C.gens();T=K*K+K+1;b.units=[N,N-1,N+1,N-3,K,K-1,K+1,K*K+1,T];powers=[b.o]
 for j in range(1,51):powers.append(b.pmul(powers[-1],T))
 def convert(row,monomials):
  D=a.o
  for p,d in row:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);raw=[a.pmul(p,D//d)for p,d in row];parities={((m[1]+phase[1]+phase[3])%2)for p,phase in zip(raw,monomials)for m in p.to_dict()};assert len(parities)<=1;parity=next(iter(parities),0);atmax=max([0]+[(m[1]+phase[1]+phase[3]-parity)//2 for p,phase in zip(raw,monomials)for m in p.to_dict()]);assert atmax<=50;answer=b.z
  groups=[{}for j in range(atmax+1)]
  for p,phase in zip(raw,monomials):
   for m,c in p.to_dict().items():
    assert m[2]==0;exponent=(m[1]+phase[1]+phase[3]-parity)//2;at=(m[0],phase[0],phase[1],phase[2],m[3]);groups[exponent][at]=groups[exponent].get(at,0)+c
  answer=b.C.from_dict(groups[atmax])
  for j in range(atmax-1,-1,-1):answer=b.bound(b.pmul(answer,T)+b.pmul(b.C.from_dict(groups[j]),K**(atmax-j)))
  unit=b.o
  if answer:
   for f in b.units:
    while not answer.is_constant()and not answer%f:answer=answer//f;unit=b.pmul(unit,f)
  b.unit(unit);return answer,{'actual_uniform_workingunit_denominator':a.encode(a.poly(D)),'row_u_parity_removed':int(parity),'row_k_power_clearance':int(atmax),'actual_on_K_zero_derived_unit_content_removed':b.encode(b.poly(unit))}
 polys=[];records=[]
 for idx,row in enumerate(rows):
  p,r=convert(row,mons)
  print("CU_K0_HORNER_ROW",idx,"products",b.products,"seconds",time.monotonic()-st,flush=True)
  if p:polys.append(p);records.append(r)
 pf=json.load(open(ROOT/'work/A_zero_C_equals_u_actual_principal_P_four.json'));pm=[tuple(m)for m,v in pf['actual_normalized_principal_P']];pv=[a.decode(v)for m,v in pf['actual_normalized_principal_P']];P,pr=convert(pv,pm);out={'status':'ACTUAL_C_EQUALS_U_CLOSED_K_ORIGINAL_AS_NECESSARY_AFFINE_Q_AND_PRINCIPAL_P_SOURCE','parameters':['n','s','f','g','k'],'actual_original_positive_quadric_source_texts':list(map(str,polys)),'actual_original_positive_source_unit_map_records':records,'actual_original_principal_P_text':str(P),'actual_P_workingunit_map_record':pr,'phase_convention':'S=s,F=u*f,G=g,b=u;u2=(k2+k+1)/k,beta!=0;no root choice','all_closed_K_workingunit_justifications':'kunit,K0impliesT=k*u2,k2+1=k*(u2-1),(k+1)2=k*(u2+1);allnonzero on regularu andk2!=1','native_parameter_products':a.products,'native_parameter_max_degrees':a.maxdegrees,'native_mapped_products':b.products,'native_mapped_max_degrees':b.maxdegrees,'native_max_coefficient_bits':max(a.maxbits,b.maxbits),'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_K_zero_affine_Horner_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_K_ZERO_AFFINE_SOURCE',len(polys),a.products,b.products,b.maxdegrees,b.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
