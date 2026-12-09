"""ClosedL one actual beta phase via two linear equations with unit determinant.
Use the four-unitQ source, not the stopped whole four-variable ideal.
All determinant/coordinate denominators are declared AS working units.
"""
import itertools,json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));x=json.load(open(ROOT/'work/A_zero_C_equals_u_L_zero_four_frame_affine_source.json'));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('r','s','f','g','k'));R,S,F,G,K=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*5;a.units=[R,R-1,R+1,R*R-R+1,R*R+1,K,K-1,K+1,R*K-K*K-K-1,R-2*K-1,R-3*K-2];polys=[a.bound(fmpq_mpoly(t,a.C))for t in x['source_texts']]
 def coeff(p,phase):return a.poly(a.C.from_dict({(m[0],0,0,0,m[-1]):c for m,c in p.to_dict().items()if m[1:4]==phase}))
 rows=[[coeff(polys[i],p)for p in((0,1,0),(0,0,1),(0,0,0))]for i in(4,10)]
 for i in(4,10):assert all(m[1:4]in((0,1,0),(0,0,1),(0,0,0))for m in polys[i].to_dict())
 A,B,E=rows[0];C,D,H=rows[1];det=a.sub(a.mul(A,D),a.mul(B,C));a.unit(det[0]);a.unit(det[1]);assert det==a.poly(-32*K*(K-1)*(R+1)*(R-2*K-1)*(R*K-K*K-K-1)*(R-1)**2*(K+1)**3*R**3);Fi=a.mul(a.sub(a.mul(B,H),a.mul(D,E)),a.inv(det));Gi=a.mul(a.sub(a.mul(C,E),a.mul(A,H)),a.inv(det))
 for v,w,t in rows:assert a.total([a.mul(v,Fi),a.mul(w,Gi),t])==a.Z
 Scoef=coeff(polys[2],(1,0,0));a.unit(Scoef[0]);a.unit(Scoef[1])
 def evaluate(p,Si):
  groups={}
  for m,c in p.to_dict().items():phase=m[1:4];at=(m[0],0,0,0,m[-1]);groups.setdefault(phase,{})[at]=c
  powers=[]
  for v in(Si,Fi,Gi):powers.append([a.O,v,a.mul(v,v)])
  out=a.Z
  for phase,dd in groups.items():
   assert max(phase)<=2;v=a.poly(a.C.from_dict(dd))
   for i,d in enumerate(phase):v=a.mul(v,powers[i][d])
   out=a.add(out,v)
  return out
 p2nos=polys[2]-a.pmul(Scoef[0],S)//Scoef[1];assert p2nos.degrees()[1]<=0;Si=a.mul(a.neg(evaluate(p2nos,a.Z)),a.inv(Scoef));assert evaluate(polys[2],Si)==a.Z;values=[evaluate(p,Si)for p in polys];P=evaluate(a.bound(fmpq_mpoly(x['actual_P_text'],a.C)),Si);scales=[];primitive=[]
 for val in values:
  p,d=val;a.unit(d);U=a.o
  if p:
   for f in a.units:
    while not p.is_constant()and not p%f:p=p//f;U=a.pmul(U,f)
  scale=a.norm(d,U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(val,scale)==a.poly(p);primitive.append(p);scales.append(scale)
 for v in(Fi,Gi,Si):a.unit(v[1])
 out={'status':'ACTUAL_C_EQUALS_U_L_ZERO_ONE_BETA_SOURCE_FROM_UNIT_TWO_LINEAR_DETERMINANT','actual_linear_source_indices':[4,10],'actual_linear_coefficients':[[a.encode(v)for v in row]for row in rows],'actual_two_linear_determinant_unit':a.encode(det),'actual_s_f_g_from_normalized_beta':[a.encode(v)for v in(Si,Fi,Gi)],'actual_original19Q_scalar_necessary_values':list(map(a.encode,values)),'actual_scalar_workingunit_normalizations':list(map(a.encode,scales)),'actual_primitive_scalar_source_texts':list(map(str,primitive)),'actual_original_principal_P_scalar':a.encode(P),'actual_P_scalar_is_zero':P==a.Z,'all_two_linear_and_S_row_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_L_zero_one_beta_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_L_ZERO_ONE_BETA_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],'PZERO',P==a.Z,flush=True)
 return out
if __name__=='__main__':run()
