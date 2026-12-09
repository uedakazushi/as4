"""Freshly bind all26 scalar sources to actual original Q15/AS necessary rows.
Only working-unit normalizations; the extra small R is a positive Bezout
of two actual scalar rows, never division by the nonunit 3k+7.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();K=u*u*k-k*k-k-1;a.units.extend([k,K]);x=json.load(open(ROOT/'work/A_zero_C_zero_K_unit_AS_one_source.json'));scales=[]
 def normalize(v):
  p,d=a.decode(v);U=a.o
  for f in a.units:
   if not p:break
   while not p%f:p=p//f;U=a.pmul(U,f)
  scale=a.norm(d,U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(a.decode(v),scale)==a.poly(p);return p,scale
 L=[normalize(v)for v in x['actual_ten_beta_linear_scalar_necessary_equations']];Q=[normalize(v)for v in x['actual_original15Q_scalar_necessary_equations']];P5,P6=L[5][0],L[6][0];unit=18*(u*u-1);R=a.mul(a.poly(a.bound(P6-a.pmul(2*u*u+7,P5))),a.inv(a.poly(unit)));assert R[1]==a.o;assert a.poly(P5)==a.mul(a.poly(3*k+7),R);assert a.poly(P6)==a.mul(a.poly(6*u*u*k+32*u*u+21*k+31),R);scales=[{'kind':'R_positive_two_scalar_rows','indices':[5,6],'weights':[a.encode(a.mul(a.poly(-(2*u*u+7)),a.inv(a.poly(unit)))),a.encode(a.inv(a.poly(unit)))]},{'kind':'Q_scalar_unit_normalization','index':10,'scale':a.encode(Q[10][1])}];polys=[R[0],Q[10][0]]
 for kind,rows in(('L',L),('Q',Q)):
  for i,(p,scale)in enumerate(rows):
   if not p:continue
   polys.append(p);scales.append({'kind':kind+'_scalar_unit_normalization','index':i,'scale':a.encode(scale)})
 assert len(polys)==26;ctx=fmpq_mpoly_ctx.get(('n','r','k'));new=[]
 for p in polys:
  dd={}
  for m,c in p.to_dict().items():assert m[2]==0 and m[1]%2==0;dd[(m[0],m[1]//2,m[3])]=c
  new.append(ctx.from_dict(dd))
 texts=list(map(str,new));out={'status':'ALL26_FRESH_SCALAR_SOURCES_POSITIVELY_BOUND_TO_ORIGINAL_Q_AND_ACTUAL_AS_ONE_SOURCE','source_texts':texts,'actual_source_positive_unit_normalizations':scales,'actual_R_positive_identity_no_3k_plus7_inverse':True,'all_r_substitutions_keep_both_u_roots':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_zero_K_unit_scalar_original_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_FRESH26_ORIGINAL_SCALAR_SOURCE_BINDING',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
