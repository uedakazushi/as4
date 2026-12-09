"""ClosedH=u²-3k-2 on C=u, K may vanish at k=1/2.
Exact Horner r=3k+2 in the original generalr positive Q source;
workingunits 3k+2 and 3k+1 is justified by regularu, no root choice or K inversion.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));x=json.load(open(ROOT/'work/A_zero_C_equals_u_general_affine_r_source.json'));old=fmpq_mpoly_ctx.get(('n','r','s','f','g','k'));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','s','f','g','k'));N,S,F,G,K=a.C.gens();R=3*K+2;a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*5;a.units=[N,N-1,N+1,N-3,K,K-1,K+1,R,3*K+1]
 def change(text):
  p=fmpq_mpoly(text,old);D=max(0,int(p.degrees()[1]));groups=[{}for j in range(D+1)]
  for m,c in p.to_dict().items():groups[m[1]][(m[0],)+m[2:]]=c
  out=a.C.from_dict(groups[D])
  for j in range(D-1,-1,-1):out=a.bound(a.pmul(R,out)+a.C.from_dict(groups[j]))
  U=a.o
  if out:
   for f in a.units:
    while not out.is_constant()and not out%f:out=out//f;U=a.pmul(U,f)
  a.unit(U);return out,len(p.to_dict()),a.encode(a.poly(U))
 polys=[];stats=[];units=[];indices=[]
 for i,text in enumerate(x['source_texts']):
  p,count,u=change(text)
  if p:polys.append(p);stats.append([count,len(p.to_dict())]);units.append(u);indices.append(i)
 P,_,pu=change(x['actual_P_text']);out={'status':'ACTUAL_C_EQUALS_U_CLOSED_J_ORIGINAL_AS_NECESSARY_SOURCE','parameters':['n','s','f','g','k'],'source_texts':list(map(str,polys)),'source_general_r_indices':indices,'source_term_counts_before_after':stats,'source_workingunit_normalizations':units,'actual_P_text':str(P),'actual_P_workingunit_normalization':pu,'logical_open':'H0=>r=3k+2,regularu=>3k+2,3k+1,k+1nonzero;kunitby177;k2!=1;K=(2k-1)(k+1);allurootskept','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_H_zero_affine_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_H_ZERO_SOURCE',len(polys),stats,a.products,a.maxdegrees,out['seconds'],flush=True);return out
if __name__=='__main__':run()
