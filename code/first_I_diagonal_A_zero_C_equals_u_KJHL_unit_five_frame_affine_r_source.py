"""C=u KJHL-unit: actual beta-normalized positive source, independentr=u².
(S,F,G,b)=(s,u*f,g,u); remove rowu parity and only working parameter
contents. This source is conditional on the retained five-unit Q frame.
"""
import itertools,json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.extend([k,u*u-2*k-1,u*u-3*k-2,u*u*k-k*k-k-1,n*u*u+u**4-u*u+1]);x=json.load(open(ROOT/'work/A_zero_C_equals_u_KJHL_unit_quadric_frame.json'));rows=[[a.decode(v)for v in row]for row in x['actual_quadric_rows']];mons=[tuple(pair.count(i)for i in range(4))for pair in itertools.combinations_with_replacement(range(4),2)];b=Arithmetic();b.C=fmpq_mpoly_ctx.get(('n','r','s','f','g','k'));N,R,S,F,G,K=b.C.gens();b.z=b.C.constant(0);b.o=b.C.constant(1);b.Z=(b.z,b.o);b.O=(b.o,b.o);b.maxdegrees=[0]*6;b.units=[N,N-1,N+1,N-3,R,R-1,R+1,K,K-1,K+1,R-2*K-1,R-3*K-2,R*K-K*K-K-1,N*R+R*R-R+1]
 def convert(row,monomials):
  D=a.o
  for p,d in row:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);raw=[a.pmul(p,D//d)for p,d in row];parities={int((m[1]+phase[1]+phase[3])%2)for p,phase in zip(raw,monomials)for m in p.to_dict()};assert len(parities)<=1;parity=next(iter(parities),0);dd={}
  for p,phase in zip(raw,monomials):
   for m,c in p.to_dict().items():assert not m[2];at=(m[0],(m[1]+phase[1]+phase[3]-parity)//2,phase[0],phase[1],phase[2],m[3]);dd[at]=dd.get(at,0)+c
  answer=b.bound(b.C.from_dict(dd));unit=b.o
  if answer:
   for f in b.units:
    while not answer.is_constant()and not answer%f:answer=answer//f;unit=b.pmul(unit,f)
  b.unit(unit);return answer,{'original_workingunit_denominator':a.encode(a.poly(D)),'row_u_parity_removed':parity,'parameter_workingunit_content_removed':b.encode(b.poly(unit))}
 polys=[];records=[];original_indices=[]
 for idx,row in enumerate(rows):
  p,rec=convert(row,mons)
  if p:polys.append(p);records.append(rec);original_indices.append(idx)
 pf=json.load(open(ROOT/'work/A_zero_C_equals_u_actual_principal_P_four.json'));P,pr=convert([a.decode(v)for m,v in pf['actual_normalized_principal_P']],[tuple(m)for m,v in pf['actual_normalized_principal_P']]);free=[i for i,p in enumerate(polys)if p.degrees()[2]<=0];out={'status':'ACTUAL_C_EQUALS_U_ALL_NONZERO_RATIOS_BETA_NORMALIZED_GENERAL_R_POSITIVE_SOURCE','parameters':['n','r','s','f','g','k'],'source_texts':list(map(str,polys)),'source_original_frame_indices':original_indices,'source_workingunit_normalizations':records,'S_free_source_indices':free,'actual_P_text':str(P),'actual_P_workingunit_normalization':pr,'phase_convention':'S=s,F=u*f,G=g,b=u,r=u2;keepsbothuroots,conditionalKJHLunit,ASgates180/181/182','native_parameter_products':a.products,'native_parameter_max_degrees':a.maxdegrees,'native_mapped_products':b.products,'native_mapped_max_degrees':b.maxdegrees,'native_max_coefficient_bits':max(a.maxbits,b.maxbits),'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_KJHL_unit_five_frame_affine_r_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_FIVE_FRAME_GENERAL_R_AFFINE_SOURCE',len(polys),len(free),a.products,b.products,b.maxdegrees,out['seconds'],flush=True);return out
if __name__=='__main__':run()
