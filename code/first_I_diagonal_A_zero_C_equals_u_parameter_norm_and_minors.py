"""Parameter-only necessary norm and two-row minors of the quadratic module.

No division by a linear coefficient or by a nonworking polynomial is used.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,K,J,H,L]
 q=json.load(open(ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json'));D=a.decode(q['actual_essential_discriminant']);gen=[[a.decode(v)for v in row]for row in q['actual_module_generators']];owners=q['actual_generator_owners'];assert len(gen)==32 and all(v['phase_power']==i%2 for i,v in enumerate(owners));rows=gen[::2];base=rows[1]
 def primitive(v):
  p,d=v;a.unit(d);unit=a.o
  if p:
   for f in a.units:
    while not p.is_constant()and not p%f:p=p//f;unit=a.pmul(unit,f)
  scale=a.norm(d,unit);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(p);return a.bound(p),scale
 norm=a.sub(a.mul(base[0],base[0]),a.mul(D,a.mul(base[1],base[1])));N,ns=primitive(norm);assert len(N.to_dict())==189 and list(N.degrees())==[3,6,12]
 sources=[N];scales=[ns];raw=[norm]
 for i,row in enumerate(rows):
  v=a.sub(a.mul(base[1],row[0]),a.mul(base[0],row[1]));p,s=primitive(v);sources.append(p);scales.append(s);raw.append(v)
 P=list(map(a.decode,q['actual_P_target']));target,ts=primitive(a.sub(a.mul(base[1],P[0]),a.mul(base[0],P[1])))
 out={'status':'ACTUAL_PARAMETER_ONLY_NORM_AND_SIXTEEN_MINOR_NECESSITIES_WITHOUT_NEW_INVERSES','base_module_generator_index':2,'base_linear_source_owner':owners[2],'actual_base_linear_coefficients':list(map(a.encode,base)),'actual_parameter_necessary_source_texts':list(map(str,sources)),'actual_raw_parameter_necessities':list(map(a.encode,raw)),'actual_parameter_necessity_unit_scales':list(map(a.encode,scales)),'actual_P_elimination_target_text':str(target),'actual_P_elimination_unit_scale':a.encode(ts),'norm_degree':[3,6,12],'norm_terms':189,'all_normalization_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_parameter_norm_and_minors.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_PARAMETER_NORM_AND_MINORS',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
