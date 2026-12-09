from pathlib import Path
import gzip,pickle,json,sys,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
from flint import fmpq_mpoly_ctx
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
s=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();LP,z,o,dec=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');C=None
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 meta=pickle.load(st)
 for i in range(22):p,x,e,loc=pickle.load(st)
 C=codec.unpack_polynomial(p,ctx);Csource_record={'polynomial':str(C),'xi_shift':x,'eta_shift':e,'localized_parameter_shifts':list(loc)}
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:header=pickle.load(st)
pivots=header['source_pool_metadata']['prefix_pivots'];basis=[]
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:
 seed=pickle.load(st)
 for i in range(594):p,x,e=pickle.load(st);basis.append(LP(codec.unpack_polynomial(p,ctx),x,e))
def value(r,p):return r.coefficient(tuple(p['monomial']))if p['kind']=='coordinate'else sum((dec(q)*r.coefficient(tuple(m))for m,q in p['weights']),z)
assert all(not(value(r,p)-o)for r,p in zip(basis,pivots));rows=[];print('NEW_C21_BLOCK_PROJECT_START',len(C),time.monotonic()-s,flush=True)
for j in range(12):
 r=LP(C*g[j])
 for k,p in enumerate(pivots):
  c=value(r,p)
  if c:r=r-c*basis[k]
 rows.append(r);print('NEW_C21_BLOCK_PROJECTED',j,len(r.p),time.monotonic()-s,flush=True)
report={'status':'EXACT_QQ_NEW_PROVEN_C21_BLOCK_594_PROJECTION_DISCOVERY','C49_index':21,'source_C_record':Csource_record,'count':12,'seconds':time.monotonic()-s};path=Path('work/3269_project_one_new_C21_block.binary.gz')
with gzip.open(path,'wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for r in rows:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
Path('work/3269_project_one_new_C21_block.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print('NEW_C21_BLOCK_ALL12_PROJECTIONS_DONE',time.monotonic()-s,flush=True)
