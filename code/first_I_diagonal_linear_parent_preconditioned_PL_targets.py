"""Lower n degree with M=3L1+nL0;same originalThreeL zero conditions.

Recover recorded unit factors before forming the actual positive target.
No division by n-1 in the linear L change;only working-base rowcontents.
Nativepolynomial24000/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_n_t_streamed_Pf_PL_source.json'));raw=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_reciprocal_n_t_source.json'));ctx=fmpq_mpoly_ctx.get(('n','t'));n,t=ctx.gens();zero,one=ctx.constant(0),ctx.constant(1);units=[n,n-1,n+1,n-3,t,t-2,t+2];rows=[{tuple(m):ctx.from_dict({(a,b):fmpq(v)for a,b,v in co})for m,co in row}for row in s['actual_unit_normalized_original_P_L_targets']];scales=[]
 for powers in s['actual_target_unit_factor_powers']:
  scale=one
  for f,e in zip(units,powers):scale*=f**e
  scales.append(scale)
 L=[[ctx.from_dict({tuple(m):fmpq(v)for m,v in c['real']})for c in row]for row in raw['actual_cleared_L_target_rows']];assert all(2*c+d==zero for c,d in zip(L[2],L[0]));M=[3*c+n*d for c,d in zip(L[1],L[0])];target={m:3*scales[1]*rows[1].get(m,zero)+n*scales[0]*rows[0].get(m,zero)for m in set(rows[0])|set(rows[1])};target={m:c for m,c in target.items()if c};gcd=zero
 for c in target.values():gcd=gcd.gcd(c)
 scale=one;powers=[]
 for f in units:
  e=0
  while gcd:
   q,rem=divmod(gcd,f)
   if rem:break
   gcd=q;scale*=f;e+=1
  powers.append(e)
 target={m:c//scale for m,c in target.items()};allrows=[rows[0],target]
 for row in allrows:
  for c in row.values():assert len(c)<=100000 and all(d<=24000 for d in c.degrees());assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in c.to_dict().values())
 pack=lambda row:[[list(m),[[int(a),int(b),str(v)]for(a,b),v in sorted(c.to_dict().items())]]for m,c in sorted(row.items())];out={'status':'EXACT_ORIGINAL_L_TARGET_CHANGE_L0_AND_M_EQUALS_3L1_PLUS_NL0','actual_unit_normalized_targets':[pack(row)for row in allrows],'actual_target_labels':['P*L0','P*(3L1+nL0)'],'actual_target_unit_factor_powers':[s['actual_target_unit_factor_powers'][0],powers],'all7_original_L2_equals_minus_half_L0_coefficients_exact':True,'actual_new_M_coefficient_n_degrees':[int(c.degrees()[0])for c in M],'original_threeL_zero_equivalent_to_L0_and_M_zero_everywhere':True,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_linear_parent_preconditioned_PL_targets.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'degrees',[list(map(int,[max(c.degrees()[j]for c in row.values())for j in range(2)]))for row in allrows],'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
