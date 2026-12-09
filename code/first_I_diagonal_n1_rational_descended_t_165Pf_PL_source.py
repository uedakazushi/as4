"""Actual165 original Pf rows and P*L0,P*L1 on the direct n1 seven source.

Only recorded structural-unit factors are divided. Native integer
polynomial24000/40000bit/100k terms/1mproducts;120s/600s/2GiB.
Finite reductions choose indices only;every selected row is regenerated.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_descended_t_source.json'));p=1009;z=fmpq_poly([]);o=fmpq_poly([1]);u=fmpq_poly([0,1]);units=[u,u-2,u+2];products=0;mons=lambda d:[tuple(w.count(j)for j in range(7))for w in itertools.combinations_with_replacement(range(7),d)];m1,m4=mons(1),mons(4)
 def dec(c):
  assert not c['imag']and c['den']==[[[0],'1']];dd={int(m[0]):fmpq(v)for m,v in c['real']};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
 C=[[{m:v for m,c in zip(m1,row)if(v:=dec(c))}for row in rr]for rr in s['actual_cleared_full_C_linear_coefficients']];L=[{m:v for m,c in zip(m1,row)if(v:=dec(c))}for row in s['actual_cleared_L_target_rows']];assert all(L[2].get(m,z)==-L[0].get(m,z)/2 for m in m1)
 labels=list(itertools.combinations(range(11),8));assert len(labels)==165
 def bound(v):
  assert v.degree()<=24000 and len(v.coeffs())<=100000;assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in v.coeffs());return v
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def add(a,b,sgn=1):
  out=dict(a)
  for m,c in b.items():out[m]=bound(out.get(m,z)+sgn*c)
  return{m:c for m,c in out.items()if c}
 def pmul(a,b):
  out={}
  for m,c in a.items():
   for n,d in b.items():mm=tuple(a+b for a,b in zip(m,n));out[mm]=bound(out.get(mm,z)+mul(c,d))
  return{m:c for m,c in out.items()if c}
 @functools.cache
 def pf(ix):
  if not ix:return{(0,)*7:o}
  out={}
  for j in range(1,len(ix)):out=add(out,pmul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),(-1)**(j+1))
  return out
 def normalize(row):
  gcd=z
  for c in row.values():gcd=gcd.gcd(c)
  scale=o;powers=[]
  for f in units:
   e=0
   while gcd:
    q,r=divmod(gcd,f)
    if r:break
    gcd=q;scale*=f;e+=1
   powers.append(e)
  return{m:c//scale for m,c in row.items()},powers
 encode=lambda row:[[list(m),list(map(str,c.coeffs()))]for m,c in sorted(row.items())];F=[];powers=[]
 for j,label in enumerate(labels):
  row,pw=normalize(pf(label));F.append(encode(row));powers.append(pw)
  if j%16==15:print('N1_T_DESCENDED_ACTUAL_PF',j+1,'of165','seconds',time.monotonic()-st,'products',products,flush=True)
  assert time.monotonic()-st<600
 P=pf(tuple(range(6)));targets=[];tp=[]
 for row in L[:2]:q,pw=normalize(pmul(P,row));targets.append(encode(q));tp.append(pw)
 out={'status':'EXACT_N1_RATIONAL_T_DESCENDED165_ACTUAL_PF_AND_TWO_P_L_TARGETS_UNIT_NORMALIZED','parameters':['t'],'excluded_C_index':11,'actual_original_Pf_labels':[list(l)for l in labels],'actual_unit_normalized_original_Pf':F,'actual_source_unit_factor_powers':powers,'actual_unit_normalized_original_P_L0_L1':targets,'actual_target_unit_factor_powers':tp,'structural_unit_factor_order':['t','t-2','t+2'],'all_original_contents_except_recorded_structuralunits_retained':True,'original_target_and_Pf_common_multiplier':'D4;P_original*L_original uses the same D4 as each original8Pf.','L2_equals_minus_half_L0_exact':True,'integer_products':products,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_rational_descended_t_165Pf_PL_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',products,flush=True);return out

if __name__=='__main__':run()
