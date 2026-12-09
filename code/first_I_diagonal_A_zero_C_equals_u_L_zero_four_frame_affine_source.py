"""L=n*u²+u4-u²+1=0 on remaining C=u KJH-unit domain.
Native Horner n=-(r²-r+1)/r; all roots and only justified unit contents.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));x=json.load(open(ROOT/'work/A_zero_C_equals_u_KJH_unit_four_frame_affine_r_source.json'));old=fmpq_mpoly_ctx.get(('n','r','s','f','g','k'));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('r','s','f','g','k'));R,S,F,G,K=a.C.gens();B=-R*R+R-1;a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*5;a.units=[R,R-1,R+1,R*R-R+1,R*R+1,K,K-1,K+1,R*K-K*K-K-1,R-2*K-1,R-3*K-2]
 def change(text):
  p=fmpq_mpoly(text,old);D=max(0,int(p.degrees()[0]));groups=[{}for j in range(D+1)]
  for m,c in p.to_dict().items():groups[m[0]][m[1:]]=c
  out=a.C.from_dict(groups[D])
  for j in range(D-1,-1,-1):out=a.bound(a.pmul(B,out)+a.pmul(a.C.from_dict(groups[j]),R**(D-j)))
  U=a.o
  if out:
   for f in a.units:
    while not out.is_constant()and not out%f:out=out//f;U=a.pmul(U,f)
  a.unit(U);return out,len(p.to_dict()),a.encode(a.poly(U)),D
 polys=[];stats=[];units=[];powers=[];indices=[]
 for i,text in enumerate(x['source_texts']):
  p,count,u,d=change(text)
  if p:polys.append(p);stats.append([count,len(p.to_dict())]);units.append(u);powers.append(d);indices.append(i)
 P,_,pu,pd=change(x['actual_P_text']);out={'status':'ACTUAL_C_EQUALS_U_L_ZERO_ORIGINAL_AS_NECESSARY_SOURCE_ON_KJH_UNIT_REMAINDER','parameters':['r','s','f','g','k'],'source_texts':list(map(str,polys)),'source_general_r_indices':indices,'source_term_counts_before_after':stats,'source_workingunit_normalizations':units,'source_r_denominator_clearance_powers':powers,'actual_P_text':str(P),'actual_P_workingunit_normalization':pu,'actual_P_r_denominator_clearance_power':pd,'logical_open':'L0=>n=-(r2-r+1)/r. n0excludedcurrentdomain=>r2-r+1unit;n1handled175=>r2+1unit; n+-1/n3 mapto(r-1)2/(r+1)2,regularu. K/J/H0ASexcluded180/181/182,soKJHunitONLYoncurrentremainingASdomain. k0done177, k2+1NOTinverted.','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_L_zero_four_frame_affine_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_L_ZERO_FOUR_FRAME_SOURCE',len(polys),stats,a.products,a.maxdegrees,out['seconds'],flush=True);return out
if __name__=='__main__':run()
