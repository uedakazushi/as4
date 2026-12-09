from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');D=json.loads(gzip.decompress(Path('work/3326_formIII_primitive_sparse_kernel.data.json.gz').read_bytes()));pf=[fmpq_mpoly(p,ctx)for p in D['pf']];rank=sorted((len(set(m[:12]for m in p.monoms())),i)for i,p in enumerate(pf));reports=[]
for count,i in rank[:20]:
 t=time.monotonic();co,fac=pf[i].factor();assert ctx.constant(co)*__import__('functools').reduce(lambda a,b:a*b,(f**e for f,e in fac),ctx.constant(1))==pf[i];rec={'index':i,'compact_terms':count,'factors':[{'polynomial':str(f),'multiplicity':int(e),'compact_degree':max(sum(m[:12])for m in f.monoms())}for f,e in fac],'seconds':time.monotonic()-t};reports.append(rec);print('PF_FACTOR',i,count,[(x['compact_degree'],x['multiplicity'])for x in rec['factors']],rec['seconds'],flush=True);Path('work/3333_formIII_sparse_Pf_factors.json').write_text(json.dumps({'status':'EXACT_QQ_MULTIVARIATE_FACTORIZATION_DISCOVERY_NOT_EXHAUSTION','results':reports,'seconds':time.monotonic()-st},indent=2,default=int)+'\n')
 if time.monotonic()-st>60:break
