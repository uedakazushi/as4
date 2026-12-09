"""Working-unit coordinate preconditioning y=C*(2x+q1), C=(r-1)²(k+1)³.
Complete the positive monic quadratic and transform every necessary linear
form and actualP. No coefficient-field pole or new inverse is introduced.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;z,o=a.Z,a.O;J=r-2*k-1;H=r-3*k-2;K=r*k-k*k-k-1;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,J,H,K,L];x=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_full_univariate_Q_P.json'));m=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_monic_quadratic_linear.json'));monic=list(map(a.decode,m['actual_monic_quadratic_coefficients']));assert monic[2]==o;C=(r-1)**2*(k+1)**3;a.unit(C);disc=a.sub(a.mul(monic[1],monic[1]),a.mul(a.poly(4*a.o),monic[0]));disc=a.mul(a.poly(C*C),disc)
 def transform(row):
  c0,c1=list(map(a.decode,row));constant=a.sub(a.mul(a.poly(2*a.o),c0),a.mul(c1,monic[1]));linear=a.mul(c1,a.inv(a.poly(C)));D=a.pmul(constant[1],linear[1]//constant[1].gcd(linear[1]));a.unit(D);pp=[a.pmul(v[0],D//v[1])for v in(constant,linear)];G=pp[0].gcd(pp[1]);U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);result=[a.mul(v,scale)for v in(constant,linear)];return result,scale
 rows=[];scales=[]
 for row in x['actual_complete_affine_linear_necessary_rows']:
  r0,s=transform(row);rows.append(r0);scales.append(s)
 P,PS=transform(x['actual_P_normalized_linear_remainder']);a.unit(disc[1]);out={'status':'WORKINGUNIT_COMPLETED_SQUARE_COMPLETE_LINEAR_NECESSARY_AND_ACTUAL_P_SOURCE','coordinate':'y=(r-1)^2*(k+1)^3*(2*x+monic_q1)','actual_completed_square_rhs':a.encode(disc),'actual_linear_necessary_rows':[[a.encode(v)for v in row]for row in rows],'actual_linear_unit_scales':list(map(a.encode,scales)),'actual_P_linear_remainder':list(map(a.encode,P)),'actual_P_linear_unit_scale':a.encode(PS),'actual_unit_coordinate_scale':a.encode(a.poly(C)),'all_coordinate_denominators_working':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_completed_square_linear_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_COMPLETED_SQUARE_LINEAR_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],'disc_terms',len(disc[0].to_dict()),'linear_profiles',[[len(v[0].to_dict())for v in row]for row in rows],'P',[len(v[0].to_dict())for v in P],flush=True);return out
if __name__=='__main__':run()
