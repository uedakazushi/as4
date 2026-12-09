from pathlib import Path
import json,sys,time
sys.path.insert(0,'code')
from flint import fmpq_mpoly,fmpq_mpoly_ctx
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['xi','eta']),ordering='lex');d=json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text());p=fmpq_mpoly(d['results'][0]['new_cubic']['polynomial'],ctx);start=time.monotonic();c,f=p.factor();records=[{'factor':str(q),'multiplicity':int(n),'terms':len(q),'compact_degrees':sorted(set(int(sum(m[:12]))for m in q.monoms()))}for q,n in f];out={'status':'EXACT_NATIVE_FACTORISATION','rational_constant':str(c),'factors':records,'seconds':time.monotonic()-start};assert c*__import__('functools').reduce(lambda a,r:a*r[0]**r[1],f,ctx.constant(1))==p;Path('work/2990_new_cubic_factorization.json').write_text(json.dumps(out,indent=2)+'\n');print([(r['terms'],r['compact_degrees'])for r in records],out['seconds'],flush=True)
