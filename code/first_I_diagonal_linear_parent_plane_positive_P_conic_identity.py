"""Full phase5 positive P*second-conic identity from ORIGINAL Q/Pf15.
All21 original coefficients and all actual parameter coefficients replayed.
Final denominators are base working units only, including h^2+1=0.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_linear_parent_n_u_polynomial_source import NUArithmetic as Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();z,o=a.Z,a.O;source=json.load(open(ROOT/'work/linear_parent_plane_conic_source.json'));q=json.load(open(ROOT/'work/linear_parent_plane_Pf_conic_quotients.json'));f=json.load(open(ROOT/'work/linear_parent_plane_quotient_quadric_frame.json'));s=json.load(open(ROOT/'work/linear_parent_plane_residual_positive_P.json'));assert s['successful_candidate']is not None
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
 Q=decode(q['actual_monic_Q']);T=decode(q['actual_normalized_reduced_second_conic']);P=decode(q['actual_unit_normalized_mainP']);PF=list(map(decode,source['actual_Pf15_on_plane']));original_conics=list(map(decode,source['actual_two_constructed_conic_targets']));WP=list(map(decode,s['successful_candidate']['actual_P_positive_basis_weights']));WF=[[a.decode(v)for v in row]for row in f['actual_reduced_positive_source_weights']];qiscales=list(map(a.decode,f['actual_source_unit_scales']));pfscales=list(map(a.decode,q['actual_Pf_unit_scales']));positive=[]
 for i in range(15):
  w={}
  for k in range(len(WP)-1):w=add(w,scale(WP[k+1],a.mul(WF[k][i],a.inv(qiscales[i]))))
  positive.append(scale(w,a.inv(pfscales[i])))
 target=mul(P,T);residual=dict(target)
 for w,pf in zip(positive,PF):residual=add(residual,scale(mul(w,pf),a.neg(o)))
 def divideQ(poly):
  R=dict(poly);W={}
  while any(m[2]>=2 for m in R):
   m=max((m for m in R if m[2]>=2),key=lambda m:(m[2],m[0],m[1]));v=R[m];n=(m[0],m[1],m[2]-2);W[n]=a.add(W.get(n,z),v);R=add(R,scale(mul({n:v},Q),a.neg(o)))
  assert add(R,mul(W,Q))==poly;return R,W
 rem,Qweight=divideQ(residual);assert not rem,('FULL_P_CONIC_POSITIVE_REMAINDER',rem)
 replay=mul(Qweight,Q)
 for w,pf in zip(positive,PF):replay=add(replay,mul(w,pf))
 assert replay==target
 # Both original constructed conics, including their literal coefficients.
 r0,c0=divideQ(original_conics[0]);assert not r0 and set(c0)=={(0,0,0)};a.unit(c0[(0,0,0)][0]);a.unit(c0[(0,0,0)][1]);tc=a.decode(q['actual_second_conic_unit_scale']);r1,c1=divideQ(add(original_conics[1],scale(T,a.neg(tc))));assert not r1
 for pp in positive+[Qweight]:
  for v in pp.values():a.unit(v[1])
 for sc in qiscales+pfscales+[a.decode(q['actual_mainP_unit_scale']),tc]:a.unit(sc[0]);a.unit(sc[1])
 out={'status':'ALL_CLOSED_PROVED_PLANE_ORIGINAL_P_UNIT_Q_PF15_IMPLIES_BOTH_CONSTRUCTED_CONICS','actual_mainP_unit_normalization':q['actual_mainP_unit_scale'],'actual_monic_Q':encode(Q),'actual_second_conic_mod_Q_unit_normalization':q['actual_second_conic_unit_scale'],'actual_normalized_second_conic':encode(T),'actual_P_times_second_conic_positive_Pf15_weights':list(map(encode,positive)),'actual_P_times_second_conic_positive_Q_weight':encode(Qweight),'actual_first_original_conic_unit_Q_weight':encode(c0),'actual_second_original_conic_minus_unitT_Q_weight':encode(c1),'all21_phase5_positive_identity_coefficients_exact':True,'all12_original_two_conic_coefficients_exact':True,'all_final_denominators_base_workingunits_only':True,'no_h2_plus1_or_L_H_q0_inverse_required':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_plane_positive_P_conic_identity.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL21_NATIVE_POSITIVE_P_CONIC_COEFFICIENTS',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
