from pathlib import Path
import json,gzip,time,hashlib
from flint import fmpz_mpoly_ctx,fmpz_mpoly
st=time.monotonic();ctx=fmpz_mpoly_ctx.get(('s','q','u'),ordering='lex');polys=[];records=[];texts=[]
assert json.load(open('work/4690_global_integer_residual_verified.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
for j in range(2):
 p=Path('work/4690_global_integer_residual_verified.target'+str(j)+'.literal.json.gz');data='';value=None
 with gzip.open(p,'rt') as f:
  while value is None:
   chunk=f.read(65536);assert chunk;data+=chunk;assert len(data)<30000000
   key='"common_denominator":';index=data.find(key)
   if index>=0:
    try:value,end=json.JSONDecoder().raw_decode(data[index+len(key):])
    except json.JSONDecodeError:continue
 assert isinstance(value,str);P=fmpz_mpoly(value,ctx);assert P;polys.append(P);texts.append(value);records.append({'target':j,'integer_terms':len(P.to_dict()),'degrees':list(map(int,P.degrees())),'sha256_polynomial_text':hashlib.sha256(value.encode()).hexdigest()});print('EXTRACTED_VERIFIED_GLOBAL_DENOMINATOR',records[-1],time.monotonic()-st,flush=True)
Path('work/4724_global_denominator_literals.json.gz').write_bytes(gzip.compress(json.dumps({'variable_order':['s','q','u'],'verified_integer_common_denominators':texts},separators=(',',':')).encode(),mtime=0));G=polys[0].gcd(polys[1]);print('GLOBAL_DENOMINATOR_GCD',len(G.to_dict()),list(map(int,G.degrees())),time.monotonic()-st,flush=True);Path('work/4724_global_denominator_gcd.txt').write_text(str(G)+'\n');report={'status':'EXTRACTED_AND_GCD_VERIFIED_FACTORING_PENDING','records':records,'gcd_terms':len(G.to_dict()),'gcd_degrees':list(map(int,G.degrees()))};Path('work/4724_global_denominator_factorization.json').write_text(json.dumps(report,indent=2)+'\n')
for j,P in enumerate(polys):
 constant,fs=P.factor();product=ctx.constant(constant);factors=[]
 for f,e in fs:product*=f**e;factors.append({'exponent':int(e),'polynomial':str(f),'terms':len(f.to_dict()),'degrees':list(map(int,f.degrees()))})
 assert product==P;records[j]['content']=str(constant);records[j]['factors']=factors;print('PASS_GLOBAL_DENOMINATOR_FACTORIZATION',j,[(r['exponent'],r['terms'],r['degrees']) for r in factors],time.monotonic()-st,flush=True);Path('work/4724_global_denominator_factorization.json').write_text(json.dumps(report,indent=2)+'\n')
report['status']='PASS_EXACT_TWO_GLOBAL_INTEGER_DENOMINATOR_FACTORIZATIONS';report['seconds']=time.monotonic()-st;Path('work/4724_global_denominator_factorization.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
