"""Full original Q/Pf positive P*two-coordinate identities over closedH[r].

Exact all21phase coefficients and BOTH quadratic-field components.
Only rational-number denominators cleared; native integer convolution.
1mproducts/24000degree/40000bit/100kterms,120s stages/600s/2GiB.
"""
import argparse,json,math,resource,signal,time
from flint import fmpq,fmpq_poly,fmpz_poly
from first_I_diagonal_q0_real_Q_plane_conic_matrix import build
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

def run(candidate_path):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));can=archive(candidate_path);epsilon=can['field_metadata']['epsilon'];variant=can['field_metadata']['variant'];d=build(epsilon,variant);assert d['field_metadata']['actual_source_column_indices']==can['field_metadata']['actual_source_column_indices'];assert d['pinned_inputs']==can['pinned_inputs'];selected=d['field_metadata']['actual_source_column_indices'];c1=6;weights=can['weights'];zero=fmpz_poly([]);products=0;maxbits=0;maxdegree=0
 def bound(p):
  nonlocal maxbits,maxdegree
  maxbits=max(maxbits,int(p.height_bits()));maxdegree=max(maxdegree,int(p.degree()));assert maxbits<=40000 and maxdegree<=24000 and p.degree()+1<=100000;return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def fmul(A,B):
  a,b=A;c,d=B;p0=mul(a,c);p1=mul(b,d);p2=mul(bound(a+b),bound(c+d));return(bound(p0-p1),bound(p2-p0-(c1+1)*p1))
 def co_pair(co):
  out=[]
  for part in range(2):
   vals={j:fmpq(c)for j,p,c in co if p==part};assert all(0<=j<=1600 and p in[0,1]for j,p,c in co);out.append(fmpq_poly([vals.get(j,0)for j in range(max(vals,default=-1)+1)]))
  assert len({(j,p)for j,p,c in co})==len(co);return tuple(out)
 Wq=[{j:co_pair(co)for j,co in wh}for wh in weights];Qq=tuple(fmpq_poly(list(map(fmpq,co)))for co in can['Q_in_r_field_coefficients']);Dw=1;Df=1;used=sorted({j for wh in Wq for j in wh})
 for pair in[Qq]+[v for wh in Wq for v in wh.values()]:
  for q in pair:Dw=math.lcm(Dw,int(q.denom()));assert Dw.bit_length()<=40000
 for j in used:
  for pair in d['all_field_columns'][selected[j]].values():
   for q in pair:Df=math.lcm(Df,int(q.denom()));assert Df.bit_length()<=40000
 for tar in d['all_field_targets']:
  for pair in tar.values():
   for q in pair:Df=math.lcm(Df,int(q.denom()));assert Df.bit_length()<=40000
 def ipair(pair,D):return tuple(mul(q.numer(),fmpz_poly([D//int(q.denom())]))for q in pair)
 W=[{j:ipair(pair,Dw)for j,pair in wh.items()}for wh in Wq];Q=ipair(Qq,Dw);rhs=[[zero,zero]for _ in range(42)];print('Q0_REAL_Q_CONIC_NATIVE_INPUT','epsilon',epsilon,'variant',variant,'used',len(used),'qdegree',max(q.degree()for q in Q),'denbits',[Dw.bit_length(),Df.bit_length()],'seconds',time.monotonic()-st,flush=True)
 for count,j in enumerate(used):
  signal.alarm(120)
  for i,pair in d['all_field_columns'][selected[j]].items():
   F=ipair(pair,Df)
   for h in range(2):
    if j not in W[h]:continue
    a,b=fmul(F,W[h][j]);rhs[2*i+h][0]=bound(rhs[2*i+h][0]+a);rhs[2*i+h][1]=bound(rhs[2*i+h][1]+b)
  assert time.monotonic()-st<600
 for h in range(2):
  signal.alarm(120)
  for i in range(21):
   tar=d['all_field_targets'][h].get(i,(fmpq_poly([]),fmpq_poly([])));L=fmul(Q,ipair(tar,Df));assert tuple(rhs[2*i+h])==L,('all_original_phase_field_identity',i,h)
  print('PASS_Q0_REAL_Q_CONIC_ALL21_PHASE_BOTH_FIELD_COMPONENTS',epsilon,variant,h,'products',products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_CLOSED_Q0_REAL_Q_ORIGINAL_Q_PF_POSITIVE_Q_TIMES_P_TIMES_BOTH_CONSTRUCTED_CONICS','epsilon':epsilon,'variant':variant,'minimal_polynomial':[1,6,1],'Q_in_r_field_coefficients':can['Q_in_r_field_coefficients'],'positive_weights':weights,'actual_source_column_indices':selected,'actual_source_labels':d['field_metadata']['actual_source_labels'],'all_two_times21_phase_both_field_coefficients_exact':True,'integer_polynomial_products':products,'maximum_native_coefficient_bits':maxbits,'maximum_native_r_degree':maxdegree,'numeric_denominator_clearing_bits':[Dw.bit_length(),Df.bit_length()],'pinned_inputs':d['pinned_inputs'],'actual_source_and_target_unit_normalization_ledger':d['field_metadata']['normalization_unit_ledger'],'source_unit_normalization_native_products':d['field_metadata']['native_field_products'],'source_unit_normalization_max_degree':d['field_metadata']['native_max_degree'],'all_source_and_target_unit_divisions_exact':True,'scope':'Atq0,epsilonindexesREAL/ycomponent(0or1),notybranch. Actualnecessary30realQandSchurPf vanish;PunitimpliesbothdisplayedconiccomponentszeroawayQroots;commonpolesneedclosing.','seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;print('PASS_NATIVE_Q0_REAL_Q_CONIC_POSITIVE_IDENTITIES',epsilon,variant,'products',products,'bits',maxbits,'degree',maxdegree,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--candidate',required=True);ap.add_argument('--save-to');a=ap.parse_args();out=run(a.candidate)
 if a.save_to:write_new_archive(ROOT/a.save_to,out)
