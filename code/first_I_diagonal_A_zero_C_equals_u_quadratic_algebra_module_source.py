"""Finite rank-two quadratic-algebra module for minimal actualP membership.
Normalize the completed-square discriminant by a square working unit;
include each necessary linear form and its phase multiple modulo z²=D.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;z,o=a.Z,a.O;J=r-2*k-1;H=r-3*k-2;K=r*k-k*k-k-1;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,J,H,K,L];x=json.load(open(ROOT/'work/A_zero_C_equals_u_completed_square_linear_source.json'));W=r*(r-1)**2*(k+1)**2;a.unit(W);phase_scale=a.norm(W,K*L);disc=a.mul(a.decode(x['actual_completed_square_rhs']),a.inv(a.mul(phase_scale,phase_scale)));assert disc[1]==a.o
 def normalize(row):
  D=a.o
  for p,d in row:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in row];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);return[a.mul(v,scale)for v in row],scale
 assert not disc[0]%K;essential=disc[0]//K;assert len(essential.to_dict())==88 and list(essential.degrees())==[2,5,6];assert a.pmul(K,essential)==disc[0]
 generators=[];owners=[]
 for i,raw in enumerate(x['actual_linear_necessary_rows']):
  A,B=list(map(a.decode,raw));B=a.mul(B,phase_scale);base,base_scale=normalize([A,B])
  if not any(v[0]for v in base):continue
  for phase,row in((0,base),(1,[a.mul(base[1],disc),base[0]])):
   new,scale=normalize(row);assert all(v[1]==a.o for v in new);generators.append(new);owners.append({'linear_source_index':i,'phase_power':phase,'base_unit_scale':a.encode(base_scale),'generator_unit_scale':a.encode(scale)})
 P=list(map(a.decode,x['actual_P_linear_remainder']));P[1]=a.mul(P[1],phase_scale);P,pscale=normalize(P);P2=[a.add(a.mul(P[0],P[0]),a.mul(a.mul(P[1],P[1]),disc)),a.mul(a.poly(2*a.o),a.mul(P[0],P[1]))];P2,p2scale=normalize(P2);work=a.o
 for f in a.units:work=a.pmul(work,f)
 out={'status':'ACTUAL_P_AND_P_SQUARE_TARGETS_IN_FINITE_QUADRATIC_ALGEBRA_MODULE','parameters':['n','r','k'],'phase_convention':'z=K*L*y/[r(r-1)^2(k+1)^2],z²=polynomial_essential_discriminant','actual_essential_discriminant':a.encode(disc),'actual_88_term_discriminant_factor':a.encode(a.poly(essential)),'actual_phase_scale_unit':a.encode(phase_scale),'actual_generator_owners':owners,'actual_module_generators':[[a.encode(v)for v in row]for row in generators],'source_vector_texts':['['+','.join(str(v[0])for v in row)+']'for row in generators],'actual_P_target':list(map(a.encode,P)),'actual_P_target_unit_scale':a.encode(pscale),'actual_P_square_target':list(map(a.encode,P2)),'actual_P_square_target_unit_scale':a.encode(p2scale),'P_target_text':'['+','.join(str(v[0])for v in P)+']','P_square_target_text':'['+','.join(str(v[0])for v in P2)+']','parameter_workingunit_D_text':str(work),'all_phase_multiple_and_target_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_QUADRATIC_ALGEBRA_MODULE_SOURCE',len(generators),a.products,a.maxdegrees,a.maxbits,out['seconds'],'disc_terms',len(disc[0].to_dict()),'disc_den',str(disc[1]),flush=True);return out
if __name__=='__main__':run()
