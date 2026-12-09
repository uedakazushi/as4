from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
codec=import_module('2977_native_polynomial_binary');ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');start=time.monotonic();stats=[]
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['basis_count']):
  rec,x,e=pickle.load(st);p=codec.unpack_polynomial(rec,ctx)
  if i>=460:
   c=p.leading_coefficient();stats.append({'index':i,'terms':len(p),'degrees':list(map(int,p.degrees()[-2:])),'leading_coefficient_bits':max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length()),'shifts':[x,e],'pivot_kind':h['summary']['pivots'][i]['kind']})
Path('work/3122_known609_seed_diagnostics.json').write_text(json.dumps({'status':'CACHE_METRICS_ONLY','stats':stats,'seconds':time.monotonic()-start},indent=2)+'\n')
for k in [460,463,464,478,479,480,500,520,540,560,580,590,600,605,608]:print(next(x for x in stats if x['index']==k),flush=True)
print('SEED_DIAGNOSTICS_DONE',time.monotonic()-start,flush=True)
