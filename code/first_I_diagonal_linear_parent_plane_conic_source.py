"""Actual physical h/u constructed conics and original Pf on the proved plane."""
import itertools,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_linear_parent_n_u_polynomial_source import NUArithmetic as Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;z,o=a.Z,a.O
 src=json.load(open(ROOT/'work/linear_parent_n_u_polynomial_source.json'));prior=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');frame=json.load(open(ROOT/'work/linear_parent_n_u_unit_quadric_frame_open_n1.json'));pf=json.load(open(ROOT/'work/linear_parent_n_u_Pf15_P_source.json'));scales=list(map(a.decode,src['actual_SFW_to_polynomial_source_column_units'][:3]));powercache={}
 def power(p,j):
  key=(str(p),j)
  if key not in powercache:powercache[key]=a.o if j==0 else a.pmul(power(p,j-1),p)
  return powercache[key]
 t=a.norm(u*u+1,u);tp=[o]
 for i in range(4):tp.append(a.mul(tp[-1],t))
 targets=[]
 for row in prior['source_conics']:
  target={}
  for m,co in row:
   v=a.total(a.mul(a.poly(a.C.constant(fmpq(q))*power(h,i)),tp[j])for(i,j),q in co)
   for j,k in enumerate(m):
    for repeat in range(k):v=a.mul(v,scales[j])
   target[tuple(m)]=v
  # Retain the exact target. No nonunit content division is used.
  targets.append(target)
 def rawdecode(row):return{tuple(m[:3]):a.poly(a.C.from_dict({(i,j):fmpq(v)for i,j,v in co}))for m,co in row if not any(m[3:])}
 P=rawdecode(pf['actual_unit_normalized_mainP']);PF=list(map(rawdecode,pf['actual_unit_normalized_Pf_rows']));Q={tuple(m[:3]):a.decode(v)for m,v in zip(frame['actual_phase_monomials'],frame['actual_quadric_frame'][0])if not any(m[3:])and v['real']};assert Q[(0,0,2)]==o
 originalQ=json.load(open(ROOT/'work/linear_parent_n_u_original_Q_source.json'));direct_Q_record=None
 for index,row in enumerate(originalQ['actual_Q_rows']):
  direct={tuple(m[:3]):a.poly(a.C.from_dict({(i,j):fmpq(v)for i,j,v in co}))for m,co in row if not any(m[3:])};lead=direct.get((0,0,2),z)
  if not lead[0]:continue
  try:a.unit(lead[0]);a.unit(lead[1])
  except AssertionError:continue
  assert{m:a.mul(v,a.inv(lead))for m,v in direct.items()if v[0]}==Q;direct_Q_record={'original_Q_index':index,'actual_direct_original_Q_over_monic_Q_unit':a.encode(lead),'all6_direct_original_plane_Q_coefficients_exact':True};break
 assert direct_Q_record is not None
 def add(A,B):
  out=dict(A)
  for k,v in B.items():out[k]=a.add(out.get(k,z),v)
  return{k:v for k,v in out.items()if v[0]}
 def mul(A,B):
  out={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(i+j for i,j in zip(m,n));out[k]=a.add(out.get(k,z),a.mul(v,w))
  return{k:v for k,v in out.items()if v[0]}
 def reduceQ(poly):
  R=dict(poly);W={}
  while any(m[2]>=2 for m in R):
   m=max((m for m in R if m[2]>=2),key=lambda m:(m[2],m[0],m[1]));v=R[m];n=(m[0],m[1],m[2]-2);W[n]=a.add(W.get(n,z),v);term=mul({n:a.neg(v)},Q);R=add(R,term)
  assert add(R,mul(W,Q))==poly;return R,W
 reducedtargets=[]
 for idx,T in enumerate(targets):
  red,weight=reduceQ(T);reducedtargets.append(red);print('ACTUAL_HU_CONIC_REMAINDER',idx,[(m,str(v[0].factor())[:450],str(v[1].factor())[:450])for m,v in red.items()],flush=True)
 source=[];labels=[]
 for i,row in enumerate(PF):
  for j in range(3):
   mon=tuple(int(j==k)for k in range(3));v,w=reduceQ(mul(row,{mon:o}));source.append(v);labels.append([i,j])
 targetproducts=[reduceQ(mul(P,T))[0]for T in targets]
 def encode(A):return[[list(m),a.encode(v)]for m,v in sorted(A.items())]
 out={'actual_direct_original_necessary_monic_Q':direct_Q_record,'actual_original_SFW_unit_scales':list(map(a.encode,scales)),'actual_two_constructed_conic_targets':list(map(encode,targets)),'actual_original_necessary_monic_quadric':encode(Q),'actual_reduced_conic_targets':list(map(encode,reducedtargets)),'actual_P_on_plane':encode(P),'actual_Pf15_on_plane':list(map(encode,PF)),'actual_reduced_Pf_phase1_sources':list(map(encode,source)),'actual_reduced_Pf_phase1_labels':labels,'actual_reduced_P_times_two_targets':list(map(encode,targetproducts)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_plane_conic_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ACTUAL_HU_PLANE_CONIC_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
