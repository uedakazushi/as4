from pathlib import Path
import json,gzip,pickle,sys,time,hashlib
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');L,zero,one,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary')
with gzip.open('work/3139_small594_source_pool.binary.gz','rb')as st:
 summary=pickle.load(st);n=summary['total_source_pool']+len(summary['target_forms']);rows=[]
 for i in range(n):p,x,e,loc=pickle.load(st);rows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
assert hashlib.sha256(Path('work/2979_native_basis609.binary.gz').read_bytes()).hexdigest()==summary['known_seed_sha256'];basis=[]
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:
 seed=pickle.load(st)
 for i in range(summary['prefix']):p,x,e=pickle.load(st);basis.append(L(codec.unpack_polynomial(p,ctx),x,e))
def pv(p):return tuple(map(int,p['monomial']))if p['kind']=='coordinate'else{'weights':[(tuple(map(int,m)),decode(q))for m,q in p['weights']]}
pivots=[pv(p)for p in summary['prefix_pivots']]
def value(r,p):return r.coefficient(p)if isinstance(p,tuple)else sum((q*r.coefficient(m)for m,q in p['weights']),zero)
assert all(not(value(b,p)-one)for b,p in zip(basis,pivots));last=[0]*n;stage=time.monotonic();stop=False
print('SMALL594_NATIVE_PROJECTION_START',n,len(basis),time.monotonic()-start,flush=True)
for i,row in enumerate(rows):
 for j in range(len(basis)):
  c=value(row,pivots[j])
  if c:row=row-c*basis[j]
  last[i]=j+1
  if time.monotonic()-stage>170:stop=True;break
 rows[i]=row
 if i%5==0 or stop:print('SMALL594_NATIVE_PROJECTED',i,last[i],len(row.p),time.monotonic()-stage,flush=True)
 if stop:break
out={'status':'EXACT_QQ_NATIVE_PREFIX594_NECESSARY_ROW_PROJECTION_CACHE_NOT_FRESH_PROOF','source_pool_metadata':summary,'last_prefix_positions':last,'projection_complete':all(j==len(basis)for j in last),'source_count':summary['total_source_pool'],'target_count':len(summary['target_forms']),'row_numerator_terms':[len(r.p)for r in rows],'stage_seconds':time.monotonic()-stage};Path('work/3140_small594_native_projection.json').write_text(json.dumps(out,indent=2,default=int)+'\n');path=Path('work/3140_small594_native_projection.binary.gz');tmp=Path(str(path)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as st:
 pickle.dump(out,st,protocol=5)
 for r in rows:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
tmp.replace(path);print('SMALL594_NATIVE_CACHE_SAVED',out['projection_complete'],last.count(len(basis)),n,path.stat().st_size,time.monotonic()-start,flush=True)
