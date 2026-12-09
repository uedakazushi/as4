from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();codec=import_module('2977_native_polynomial_binary');ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');L,zero,one,decode=make_DLC_Laurent_space(ctx);records=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['basis_count']):
  rec,x,e,loc=pickle.load(st);p=codec.unpack_polynomial(rec,ctx);lp=L(p,x,e,loc);content=None
  for c in lp.groups().values():
   content=c.p if content is None else content.gcd(c.p)
   if content.total_degree()==0:break
  assert content;content=content/content.leading_coefficient();knownunit=L(content).unit();row={'index':i,'coefficient_content':str(content),'content_degree':int(content.total_degree()),'known_DLC_unit':knownunit,'old_terms':len(p),'primitive_terms':len(p//content),'parameter_degrees':list(map(int,p.degrees()[-2:]))};records.append(row)
Path('work/3135_second_colon49_parameter_contents.json').write_text(json.dumps({'status':'EXACT_PARAMETER_CONTENT_DIAGNOSTIC','records':records,'seconds':time.monotonic()-start},indent=2)+'\n');print('NONCONSTANT_CONTENTS',[r for r in records if r['content_degree']>0],time.monotonic()-start,flush=True)
