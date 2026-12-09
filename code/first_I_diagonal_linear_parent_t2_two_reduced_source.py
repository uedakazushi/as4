"""Characteristiczero closedt2=2 source over QQ[t]/(t2-2)[n].

Reduce actualn-reducedPf andactualP*M,thenremoveonly recordedn baseunits.
Keep beta as actualprimitive quotientpairing. All phasecoefficients kept.
Native24000/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import gzip,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_n_reduced_streamed_Pf_L0_M_source.json'));b=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_n_reduced_nil_pairing.json'));ctx=fmpq_mpoly_ctx.get(('n','t'));n,t=ctx.gens();zero,one=ctx.constant(0),ctx.constant(1);units=[n,n-1,n+1,n-3];products=0
 def reduce(c):
  dd={}
  for(a,b),v in c.to_dict().items():key=(a,b%2);dd[key]=dd.get(key,fmpq(0))+v*2**(b//2)
  out=ctx.from_dict(dd);assert len(out)<=100000 and all(d<=24000 for d in out.degrees());assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in out.to_dict().values());return out
 def dec(co):return reduce(ctx.from_dict({(a,b):fmpq(v)for a,b,v in co}))
 def normalize(row):
  g=zero
  for c in row.values():g=g.gcd(c)
  scale=one;powers=[]
  for f in units:
   e=0
   while g:
    q,rem=divmod(g,f)
    if rem:break
    g=q;scale*=f;e+=1
   powers.append(e)
  return{m:c//scale for m,c in row.items()},powers
 pack=lambda row:[[list(m),[[int(a),int(b),str(v)]for(a,b),v in sorted(c.to_dict().items())]]for m,c in sorted(row.items())];F=[];powers=[]
 for rec in s['row_files']:
  raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];row=json.loads(gzip.decompress(raw));rr,pw=normalize({tuple(m):dec(c)for m,c in row['actual_unit_normalized_phase_coefficients']if dec(c)});F.append(pack(rr));powers.append(pw)
 target,pw=normalize({tuple(m):dec(c)for m,c in s['actual_unit_normalized_original_P_L_targets'][1]if dec(c)});m1=[tuple(int(i==j)for i in range(7))for j in range(7)];beta={}
 for m,c in zip(m1,b['actual_primitive_beta_row']):
  assert not c['imag']and c['den']==[[[0,0],'1']];v=reduce(ctx.from_dict({tuple(mm):fmpq(v)for mm,v in c['real']}))
  if v:beta[m]=v
 product={}
 for m,c in target.items():
  for nn,d in beta.items():products+=1;assert products<=1000000;mm=tuple(a+b for a,b in zip(m,nn));product[mm]=reduce(product.get(mm,zero)+c*d)
 product={m:c for m,c in product.items()if c};out={'status':'EXACT_ALL_N_CLOSED_T2_TWO_N_REDUCED_PF_AND_BETA_PM_SOURCE','coefficient_field':'QQ[t]/(t^2-2),bothgeometricembeddings;keepnpolynomial','actual_original_Pf_labels':s['original_Pf_labels'],'actual_closed_unit_normalized_Pf':F,'actual_additional_closed_n_unit_factor_powers':powers,'actual_closed_P_M_unit_factor_powers':pw,'actual_closed_beta_row':pack(beta),'actual_closed_beta_times_P_M':pack(product),'actual_closed_P_M':pack(target),'additional_closed_n_unit_factor_order':['n','n-1','n+1','n-3'],'native_products':products,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_linear_parent_t2_two_reduced_source.json').write_text(json.dumps(out,indent=2)+'\n');degree=lambda row:max((a for m,co in row for a,b,v in co),default=-1);print(out['status'],'PfNdegrees',sorted({degree(row)for row in F}),'PMNdegree',degree(out['actual_closed_P_M']),'betaPMNdegree',degree(out['actual_closed_beta_times_P_M']),'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
