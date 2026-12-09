"""Exact P membership using one remaining actual Pf/conic quotient row.
No inverse of its nonunit parameter factor, nor n-1, is introduced.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_linear_parent_n_u_polynomial_source import NUArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=NUArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/linear_parent_plane_small_P_membership.json'));q=json.load(open(ROOT/'work/linear_parent_plane_Pf_conic_quotients.json'));f=json.load(open(ROOT/'work/linear_parent_plane_quotient_quadric_frame.json'))
 def decode(row):return{tuple(m):a.decode(v)for m,v in row}
 def encode(A):return[[list(m),a.encode(v)]for m,v in sorted(A.items())]
 def add(A,B):
  out=dict(A)
  for m,v in B.items():out[m]=a.add(out.get(m,z),v)
  return{m:v for m,v in out.items()if v[0]}
 def scale(A,c):return{m:a.mul(v,c)for m,v in A.items()if v[0]and c[0]}
 def mul(A,B):
  out={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(i+j for i,j in zip(m,n));out[k]=a.add(out.get(k,z),a.mul(v,w))
  return{k:v for k,v in out.items()if v[0]}
 mons=list(map(tuple,f['phase2_monomials']));RR=[{m:a.decode(c)for m,c in zip(mons,row)if c['real']}for row in f['actual_reduced_rows']];WF=[[a.decode(v)for v in row]for row in f['actual_reduced_positive_source_weights']];scales=list(map(a.decode,f['actual_source_unit_scales']));original=list(map(decode,q['actual_fifteen_Pf_second_conic_quadratic_quotients']))
 for i,row in enumerate(RR):
  replay={}
  for j,p in enumerate(original):replay=add(replay,scale(p,a.mul(WF[i][j],a.inv(scales[j]))))
  assert replay==row,('ALL75_FULL_QUOTIENT_FRAME_POSITIVE_COEFFICIENTS',i)
 target=decode(x['actual_P_remainder']);P=decode(q['actual_unit_normalized_mainP']);basis=[decode(q['actual_monic_Q'])]+RR;chosen=None;weights=None
 for i in range(3,len(RR)):
  for m in ((1,0,0),(0,1,0),(0,0,1)):
   pp=mul(RR[i],{m:o})
   if not pp:continue
   first=next(iter(pp));c=a.mul(target.get(first,z),a.inv(pp[first]))
   if scale(pp,c)!=target:continue
   try:a.unit(c[1])
   except AssertionError:continue
   weights=list(map(decode,x['actual_P_positive_four_monic_quadric_weights']))+[{}for j in range(len(RR)-3)];weights[i+1]=add(weights[i+1],{m:c});chosen={'remaining_row':i,'phase_monomial':list(m),'actual_scalar_weight':a.encode(c)};break
  if chosen:break
 assert chosen,('NO_BASEUNIT_RESIDUAL_P_MEMBERSHIP',target);replay={}
 for w,p in zip(weights,basis):replay=add(replay,mul(w,p))
 assert replay==P
 for pp in weights:
  for c in pp.values():a.unit(c[1])
 candidate={'actual_P_positive_basis_weights':list(map(encode,weights)),'actual_full_quotient_frame_rows':list(map(encode,RR)),'chosen_actual_residual':chosen,'all_ten_actual_P_coefficients_exact':True};out={'status':'ACTUAL_P_POSITIVE_IN_ORIGINAL_Q_AND_ACTUAL_PF_CONIC_QUOTIENTS_WITH_BASEUNIT_DENOMINATORS','successful_candidate':candidate,'all75_full_frame_positive_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_plane_residual_positive_P.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_LINEAR_PARENT_ACTUAL_RESIDUAL_POSITIVE_P',chosen['remaining_row'],a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
