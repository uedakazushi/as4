from pathlib import Path
import json,gzip,time,sympy as s
from flint import fmpq,nmod_poly
from sympy.polys.modulargcd import _integer_rational_reconstruction
st=time.monotonic();primes=json.loads(Path('work/3464_large_split_primes.json').read_text())['primes'];data=[json.loads(gzip.decompress(Path('work/3464_first_form_trace_Hensel_'+str(p)+'_128.json.gz').read_bytes()))for p in primes];small=json.loads(gzip.decompress(Path('work/3463_first_form_trace_1009_512.json.gz').read_bytes()));p,q=primes;mod=p*q;iv=pow(p,-1,q);missing=0;mismatch=0;maxbits=0
def reconstruct(a,b,t):
 global missing,mismatch,maxbits
 assert a['valid']and b['valid']and t['valid'];out={}
 for key in ['num','den']:
  aa,bb,tt=a[key],b[key],t[key];co=[]
  for i in range(max(len(aa),len(bb))):
   x=aa[i]if i<len(aa)else 0;y=bb[i]if i<len(bb)else 0;z=tt[i]if i<len(tt)else 0;c=x+p*((y-x)*iv%q);r=_integer_rational_reconstruction(c,mod,s.ZZ)
   if r is None:missing+=1;co.append('0');continue
   r=s.QQ.to_sympy(r);co.append(str(r));maxbits=max(maxbits,abs(int(r.p)).bit_length(),int(r.q).bit_length())
   if int(r.p)*pow(int(r.q),-1,1009)%1009!=z:mismatch+=1
  out[key]=co
 return out
f=[reconstruct(a,b,t)for a,b,t in zip(data[0]['charpoly_rational_coefficients'],data[1]['charpoly_rational_coefficients'],small['charpoly_rational_coefficients'])];g=[[reconstruct(a,b,t)for a,b,t in zip(ar,br,tr)]for ar,br,tr in zip(data[0]['trace_coordinate_rational_coefficients'],data[1]['trace_coordinate_rational_coefficients'],small['trace_coordinate_rational_coefficients'])];pairs=list(zip(f,small['charpoly_rational_coefficients']))+[(a,b)for ar,br in zip(g,small['trace_coordinate_rational_coefficients'])for a,b in zip(ar,br)]
def cv(co):return nmod_poly([int(fmpq(c).numerator)*pow(int(fmpq(c).denominator),-1,1009)%1009 for c in co],1009)
function_bad=sum(cv(a['num'])*nmod_poly(b['den'],1009)!=nmod_poly(b['num'],1009)*cv(a['den'])for a,b in pairs)
out={'status':'QQ_TRACE_FAMILY_COEFFICIENT_PROPOSALS_NOT_ORIGINAL_IDENTITY_PROOF','primes':primes,'modulus_bits':mod.bit_length(),'missing':missing,'third_prime_coefficient_mismatches':mismatch,'third_prime_function_mismatches':function_bad,'max_reconstructed_coefficient_bits':maxbits,'charpoly':f,'trace_coordinates':g,'coordinate_representation':'v_j=g_j(x,z)/f_z(x,z), f monic12, z=v10, v11=1','seconds':time.monotonic()-st};Path('work/3465_first_form_trace_QQ_proposals.json').write_text(json.dumps(out,indent=2)+'\n');print('QQ_TRACE_RECONSTRUCTION','missing',missing,'thirdmismatch',mismatch,'functionbad',function_bad,'maxbits',maxbits,time.monotonic()-st,flush=True)
