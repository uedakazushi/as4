"""Full formal integer QQ[r,s] replay of global P*ell/m candidate.
NOT point evaluation: injective encoding r^a*s^b -> T^(512a+b),
with every product's s support <512. Degree24000/40000bit/100kterms/
1mproducts;120s per target/600swhole/2GiB. Positive identities only.
"""
import argparse,hashlib,json,math,resource,signal,time
from flint import fmpq,fmpz,fmpz_poly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive

def run(candidate='work/global_real_Q_transposed_packed_polynomial_weight_candidate.json.gz'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/global_real_Q_weighted_s_transposed_source.json'));cand=archive(candidate);stride=512;Q=[int(fmpz(c))for c in cand['Q']];weights=cand['weights'];used=sorted({i for wh in weights for i,co in wh});rows={i:{m:{(a,b):fmpq(c)for a,b,c in co}for m,co in src['actual_columns'][i]}for i in used};C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();factor=(r*s-1)*r*(r-1)*(r+1)*(s*s*r-1)*(s*s*r+3);target=[{m:(C.from_dict({(a,b):fmpq(c)for a,b,c in co})*factor).to_dict()for m,co in row}for row in src['actual_targets_P_ell_m']];L=math.lcm(*(int(c.denominator)for row in rows.values()for co in row.values()for c in co.values()),*(int(c.denominator)for row in target for co in row.values()for c in co.values()));D=math.lcm(*(int(fmpq(c).denominator)for wh in weights for i,co in wh for a,b,c in co));assert L.bit_length()<=40000 and D.bit_length()<=40000;products=0;maxbits=max(L.bit_length(),D.bit_length());maxencoded=0;maxsupport=[0,0]
 def bound(p):
  nonlocal maxbits,maxencoded
  maxbits=max(maxbits,int(p.height_bits()));maxencoded=max(maxencoded,int(p.degree()));assert maxbits<=40000 and p.degree()<=24000 and len(p)<=100000;return p
 def encode(co,scale):
  out={}
  for(a,b),c in co.items():
   c=fmpq(c)*scale;assert c.denominator==1 and 0<=b<stride and 0<=a<=100;out[stride*a+b]=int(c.numerator);maxsupport[0]=max(maxsupport[0],a);maxsupport[1]=max(maxsupport[1],b)
  return bound(fmpz_poly([out.get(j,0)for j in range(max(out,default=-1)+1)]))
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 sources={i:{m:encode(co,L)for m,co in row.items()}for i,row in rows.items()};q=encode({(0,k):fmpq(c)for k,c in enumerate(Q)if c},1);reports=[]
 for h in range(2):
  signal.alarm(120);replay={};smaxW=max((b for i,co in weights[h]for a,b,c in co),default=0);smaxF=max((b for row in rows.values()for co in row.values()for a,b in co),default=0);smaxT=max((b for co in target[h].values()for a,b in co),default=0);assert smaxW+smaxF<stride and len(Q)-1+smaxT<stride
  for i,co in weights[h]:
   W=encode({(a,b):fmpq(c)for a,b,c in co},D)
   for m,F in sources[i].items():replay[m]=bound(replay.get(m,fmpz_poly([]))+mul(W,F))
  for m in range(70):
   expected=mul(q,encode(target[h].get(m,{}),D*L));assert replay.get(m,fmpz_poly([]))==expected,('actual_original_Q_Pf_identity_coefficient_mismatch',h,m)
  reports.append({'target':h,'all70phase_coefficients_exact':True,'s_product_support_upper':max(smaxW+smaxF,len(Q)-1+smaxT)});print('PASS_GLOBAL_REAL_Q_ALL_R_S_NATIVE_INTEGER_IDENTITY',h,'products',products,'bits',maxbits,'encodeddegree',maxencoded,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 out={'status':'EXACT_GLOBAL_ORIGINAL_REAL_Q_PF_POSITIVE_P_ELL_M_IDENTITIES','Q_in_physical_r':list(map(str,Q)),'actual_multiplier_r_s':'physical(rs-1)*s*(s-1)*(s+1)*(r2s-1)*(r2s+3);monomialorderphysical_s_then_r','positive_weights':weights,'numeric_weight_denominator_cleared_bits':D.bit_length(),'numeric_source_denominator_cleared':str(L),'all2times70phase_and_all_r_s_coefficients_exact':True,'formal_integer_encoding_stride':stride,'reports':reports,'native_integer_polynomial_products':products,'maximum_integer_bits':maxbits,'maximum_encoded_degree':maxencoded,'maximum_input_r_s_support':maxsupport,'source_sha256':hashlib.sha256((ROOT/'work/global_real_Q_weighted_s_transposed_source.json').read_bytes()).hexdigest(),'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/global_real_Q_transposed_integer_positive_replay.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--candidate',default='work/global_real_Q_transposed_packed_polynomial_weight_candidate.json.gz');a=ap.parse_args();run(a.candidate)
