from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');start=time.monotonic()
with gzip.open('work/3188_primitive_generic_plane_elimination.binary.gz','rb')as st:
 meta=pickle.load(st);nr=meta['source_row_count'];rows=[codec.unpack_polynomial(pickle.load(st),ctx)for i in range(nr)];targets=[codec.unpack_polynomial(pickle.load(st),ctx)for i in meta['target_indices']];assert pickle.load(st)['complete']
def groups(p):
 d={}
 for m,c in p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
 return {m:ctx.from_dict(dd)for m,dd in d.items()}
active=meta['active_sources'];i=active[0];br=rows[i];bd=groups(br);m,pivot=min(bd.items(),key=lambda a:(a[1].total_degree(),len(a[1])));results=[]
for label,r in [('source',rows[active[1]]),('target',targets[0])]:
 c=groups(r).get(m,ctx.constant(0));p=pivot*r-c*br;dd=groups(p);seed=min(dd.values(),key=lambda c:(int(c.total_degree()),len(c)));t=time.monotonic();native=p.gcd(seed);native=native/native.leading_coefficient();native_s=time.monotonic()-t;t=time.monotonic();old=seed
 for cc in dd.values():
  if old.total_degree()==0:break
  old=old.gcd(cc)
 old=old/old.leading_coefficient();assert old==native;old_s=time.monotonic()-t;rec={'row':label,'terms':len(p),'content_degree':int(native.total_degree()),'native_full_polynomial_gcd_seconds':native_s,'old_coefficientwise_gcd_seconds':old_s};results.append(rec);print('CONTENT_GCD_BENCHMARK',rec,flush=True)
Path('work/3192_parameter_content_gcd_benchmark.json').write_text(json.dumps({'results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
