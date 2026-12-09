from pathlib import Path
import json,time,concurrent.futures,gzip,hashlib,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,fmpz_poly
import sympy
ST=time.monotonic();DATA=json.load(open('work/4783_tzero_exception_invariant_pair.json'));QC=fmpq_mpoly_ctx.get(('s','q'));AD=fmpq_mpoly(DATA['H_invariant'],QC).to_dict();BD=fmpq_mpoly(DATA['H_reflected_invariant'],QC).to_dict();assert all(c.denominator==1 for c in list(AD.values())+list(BD.values()));AD={tuple(map(int,e)):int(c.numerator) for e,c in AD.items()};BD={tuple(map(int,e)):int(c.numerator) for e,c in BD.items()};DA=max(e[1] for e in AD);DB=max(e[1] for e in BD);DEGREE_BOUND=DA*max(e[0] for e in BD)+DB*max(e[0] for e in AD);LA=sum(map(abs,AD.values()));LB=sum(map(abs,BD.values()));BOUND=LA**DB*LB**DA

def modular(prime):
 st=time.monotonic();ctx=nmod_mpoly_ctx.get(('s','q'),prime);A=ctx.from_dict({e:c%prime for e,c in AD.items()});B=ctx.from_dict({e:c%prime for e,c in BD.items()});assert A.degrees()[1]==DA and B.degrees()[1]==DB;R=A.resultant(B,'q');co=[0]*(int(R.degrees()[0])+1) if R else []
 for e,c in R.to_dict().items():assert e[1]==0;co[e[0]]=int(c)
 return prime,co,time.monotonic()-st

def main():
 start=time.monotonic();primes=[];product=1;candidate=2**60
 while product<=2*BOUND:
  candidate=int(sympy.nextprime(candidate));primes.append(candidate);product*=candidate
 print('CRT_RESULTANT_RIGOROUS_BOUND',BOUND.bit_length(),'max_degree',DEGREE_BOUND,'primes',len(primes),'modulus_bits',product.bit_length(),time.monotonic()-start,flush=True);coeff=[0]*(DEGREE_BOUND+1);M=1;records=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
  pending=[pool.submit(modular,p) for p in primes]
  for n,future in enumerate(concurrent.futures.as_completed(pending),1):
   p,co,elapsed=future.result();inv=pow(M%p,-1,p)
   for i in range(DEGREE_BOUND+1):coeff[i]+=M*((((co[i] if i<len(co) else 0)-coeff[i]%p)*inv)%p)
   M*=p;records.append({'prime':p,'degree':len(co)-1,'seconds':elapsed})
   if n%5==0:print('EXACT_RESULTANT_CRT_PROGRESS',n,len(primes),'bits',M.bit_length(),'seconds',time.monotonic()-start,flush=True)
 assert M==product and M>2*BOUND;coeff=[c-M if c>M//2 else c for c in coeff];assert max(map(abs,coeff))<=BOUND;poly=fmpz_poly(coeff);assert poly;degree=int(poly.degree());literal={'coefficients':list(map(str,poly.coeffs())),'bound_L1_A':str(LA),'bound_L1_B':str(LB),'coefficient_absolute_bound_bits':BOUND.bit_length(),'Sylvester_degrees':[DA,DB],'maximum_possible_s_degree':DEGREE_BOUND,'CRT_modulus_bits':M.bit_length(),'prime_records':records,'exactness_proof':'The Sylvester determinant coefficient L1 norm is at most LA^degqB * LB^degqA. Every chosen prime preserves both qdegrees. Polynomial resultant commutes with reduction at these primes. CRT modulus exceeds twice this bound, so the centered coefficients in all degrees0..degree_bound are uniquely the exact integer resultant.','seconds':time.monotonic()-start};Path('work/4788_exact_exception_resultant_literal.json.gz').write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),mtime=0));print('PASS_RIGOROUS_EXACT_INTEGER_RESULTANT_BY_CRT_BOUND',degree,time.monotonic()-start,flush=True)
 content=poly.content();primitive=poly//fmpz_poly([content]);print('RESULTANT_PRIMITIVE_READY',int(primitive.degree()),'coefficient_bits',max(abs(int(c)).bit_length() for c in primitive.coeffs()),time.monotonic()-start,flush=True);c,factors=primitive.factor();report={'status':'PASS_EXACT_INTEGER_EXCEPTION_RESULTANT_WITH_RIGOROUS_CRT_BOUND_AND_FACTORIZATION','degree':degree,'integer_content':str(content),'primitive_content':str(c),'factors':[{'degree':int(g.degree()),'multiplicity':int(e),'coefficients':list(map(str,g.coeffs()))} for g,e in factors],'resultant_literal_sha256':hashlib.sha256(Path('work/4788_exact_exception_resultant_literal.json.gz').read_bytes()).hexdigest(),'seconds':time.monotonic()-start};Path('work/4788_exact_exception_resultant_factorization.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],[(r['degree'],r['multiplicity']) for r in report['factors']],report['seconds'],flush=True)
if __name__=='__main__':main()
