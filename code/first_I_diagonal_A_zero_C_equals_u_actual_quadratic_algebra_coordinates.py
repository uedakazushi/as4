"""Actual four phases in the essential quadratic algebra on the AS remainder.
An affine working-unit x<->z change; check the monic quadratic exactly.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;Z,O=a.Z,a.O;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,J,H,K,L];quad=json.load(open(ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json'));monic=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_monic_quadratic_linear.json'));small=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_univariate_Q_source.json'));full=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_full_univariate_Q_P.json'));D=a.decode(quad['actual_essential_discriminant']);assert D[1]==a.o;q=list(map(a.decode,monic['actual_monic_quadratic_coefficients']));X=[a.mul(a.poly(-a.o/2),q[1]),a.norm(r,2*K*L*(k+1))]
 def add(A,B):return[a.add(v,w)for v,w in zip(A,B)]
 def mul(A,B):return[a.add(a.mul(A[0],B[0]),a.mul(D,a.mul(A[1],B[1]))),a.add(a.mul(A[0],B[1]),a.mul(A[1],B[0]))]
 def scale(A,v):return[a.mul(v,w)for w in A]
 X2=mul(X,X);assert add(add(X2,scale(X,q[1])),[q[0],Z])==[Z,Z]
 def evaluate(coefs):
  out=[Z,Z];powers=[[O,Z],X,X2]
  for i,v in enumerate(coefs):out=add(out,scale(powers[i],a.decode(v)))
  return out
 F=evaluate(small['actual_f_from_x']);G=evaluate(small['actual_g_from_x']);S=evaluate(full['actual_S_from_x']);B=[O,Z]
 for A in(S,F,G,B,X):
  for p,d in A:a.unit(d)
 out={'status':'ACTUAL_S_f_g_bhat_IN_ESSENTIAL_QUADRATIC_COEFFICIENT_ALGEBRA','parameters':['n','r','k'],'actual_quadratic_relation_rhs':a.encode(D),'actual_x_from_essential_phase':list(map(a.encode,X)),'actual_phases_S_f_g_bhat':[[a.encode(v)for v in A]for A in(S,F,G,B)],'physical_phase_convention':'S=S,F=u*f,G=g,b=u*bhat,r=u2;beta normalizedbhat=1;allurootskept','actual_monic_quadratic_maps_zero':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_actual_quadratic_algebra_coordinates.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_ACTUAL_QUADRATIC_ALGEBRA_COORDINATES',a.products,a.maxdegrees,a.maxbits,out['seconds'],'profiles',[[[len(v[0].to_dict()),list(map(int,v[0].degrees())),list(map(int,v[1].degrees()))]for v in A]for A in(S,F,G,B)],flush=True);return out
if __name__=='__main__':run()
