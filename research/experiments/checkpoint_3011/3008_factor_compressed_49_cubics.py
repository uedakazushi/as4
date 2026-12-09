from pathlib import Path
import sys,gzip,pickle,json,time,functools
sys.path[:0]=['code','work']
from flint import fmpq_mpoly_ctx
from importlib import import_module
codec=import_module('2977_native_polynomial_binary');ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['xi','eta']),ordering='lex');start=time.monotonic();records=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 hdr=pickle.load(st)
 for i in range(hdr['basis_count']):
  packed,x,e,loc=pickle.load(st);p=codec.unpack_polynomial(packed,ctx);co,fs=p.factor();assert co*functools.reduce(lambda a,f:a*f[0]**f[1],fs,ctx.constant(1))==p;factors=[]
  for f,n in fs:
   degrees=sorted(set(int(sum(m[:12]))for m in f.monoms()));factors.append({'factor':str(f),'multiplicity':int(n),'compact_degrees':degrees,'terms':len(f)})
  records.append({'basis_index':i,'factors':factors,'rational_constant':str(co)});print('CUBIC_FACTOR',i,[(f['compact_degrees'],f['terms'])for f in factors],time.monotonic()-start,flush=True);Path('work/3008_factor_compressed_49_cubics.json').write_text(json.dumps({'status':'EXACT_NATIVE_FACTORIZATION_PARTIAL'if i+1<hdr['basis_count']else'PASS_EXACT_ALL49_NATIVE_FACTORIZATIONS','records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
  if time.monotonic()-start>75:break
