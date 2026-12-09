"""Actual physical h/u constructed conics and original Pf on the proved plane."""
import itertools,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;z,o=a.Z,a.O
 sf=archive('certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz')['fresh_exact_coordinate_unit_and_source_inverse'];hu=archive('certificates/first_I_diagonal_after_threeL_SFU_physical_h_u_all_closed_polynomial_five_source.json.gz')['fresh_actual_h_u_polynomial_five_source'];prior=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');frame=json.load(open(ROOT/'work/h_u_split_six_quadric_frame.json'));pf=json.load(open(ROOT/'work/SFU_h_u_adapted_Pf15_P_unit_source.json'))
 powercache={}
 def power(p,j):
  key=(str(p),j)
  if key not in powercache:powercache[key]=a.o if j==0 else a.pmul(power(p,j-1),p)
  return powercache[key]
 def poly_rs(row):
  if not row:return z
  aa=max(m[0]for m,c in row);bb=max(max(2*m[1]-m[0],0)for m,c in row);cc=max(max(m[0]-2*m[1],0)for m,c in row);num=a.z
  for(i,j),v in row:
   d=2*j-i;term=a.C.constant(fmpq(v))
   for base,k in [(h-1,i),(h+1,aa-i),(u-1,d+cc),(u+1,bb-d)]:term=a.pmul(term,power(base,k))
   num=a.bound(num+term)
  den=a.pmul(a.pmul(power(h+1,aa),power(u-1,cc)),power(u+1,bb));return a.norm(num,den)
 def dec_rs(c):assert not c['imag'];return a.mul(poly_rs(c['real']),a.inv(poly_rs(c['den'])))
 scales=[]
 for j in range(3):
  rec=sf['actual_source_column_unit_clearing_ledger'][j];sc=a.mul(a.mul(dec_rs(rec['denominator_working_unit']),a.inv(dec_rs(rec['removed_workingunit_polynomial_content']))),a.decode(hu['actual_unit_column_change_from_SFU_source'][j]['actual_hu_column_unit']));a.unit(sc[0]);a.unit(sc[1]);scales.append(sc)
 t=a.norm(u*u+1,u);tp=[o]
 for i in range(4):tp.append(a.mul(tp[-1],t))
 targets=[]
 for row in prior['source_conics_after_exact_content_divisions']:
  target={}
  for m,co in row:
   v=a.total(a.mul(a.poly(a.C.constant(fmpq(q))*power(h,i)),tp[j])for(i,j),q in co)
   for j,k in enumerate(m):
    for repeat in range(k):v=a.mul(v,scales[j])
   target[tuple(m)]=v
  # Retain the exact target. No nonunit content division is used.
  targets.append(target)
 def rawdecode(row):return{tuple(m[:3]):a.poly(a.C.from_dict({(i,j):fmpq(v)for i,j,v in co}))for m,co in row if not any(m[3:])}
 P=rawdecode(pf['actual_unit_normalized_mainP']);PF=list(map(rawdecode,pf['actual_unit_normalized_Pf_rows']));Q={tuple(m[:3]):a.decode(v)for m,v in zip(frame['actual_phase_monomials'],frame['actual_six_quadric_frame'][0])if not any(m[3:])and v['real']};assert Q[(0,0,2)]==o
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
 out={'actual_original_SFU_unit_scales':list(map(a.encode,scales)),'actual_two_constructed_conic_targets':list(map(encode,targets)),'actual_original_necessary_monic_quadric':encode(Q),'actual_reduced_conic_targets':list(map(encode,reducedtargets)),'actual_P_on_plane':encode(P),'actual_Pf15_on_plane':list(map(encode,PF)),'actual_reduced_Pf_phase1_sources':list(map(encode,source)),'actual_reduced_Pf_phase1_labels':labels,'actual_reduced_P_times_two_targets':list(map(encode,targetproducts)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/h_u_plane_conic_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ACTUAL_HU_PLANE_CONIC_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
