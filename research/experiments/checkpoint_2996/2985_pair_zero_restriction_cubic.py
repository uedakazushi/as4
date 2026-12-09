from pathlib import Path
prefix=Path('work/2981_binary_functional_unit_quartic.py').read_text().split("with gzip.open('work/2960_cubic_cache")[0]
exec(compile(prefix,'laurent_tools','exec'))
import pickle,copy
sys.path.insert(0,'work')
from importlib import import_module
codec=import_module('2977_native_polynomial_binary')
with gzip.open('work/2979_native_basis609.binary.gz','rb')as stream:
 header=pickle.load(stream);inputbasis=[]
 for i in range(header['basis_count']):
  rec,x,e=pickle.load(stream);inputbasis.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e))
 footer=pickle.load(stream);assert footer['all_polynomial_roundtrips_exact']
assert len(inputbasis)==609
# The first464 verified original block pivots involve no S. Later rows
# already have zero value at those coefficient functionals.
pastpivots=[decpivot(v)for v in header['summary']['pivots'][:464]]
assert all(isinstance(v,tuple) and v[11]==0 for v in pastpivots)

def restriction(row):return Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e)
_functional_original=functional_for
def functional_for(row):
 coeffs=list(row.groups().values());common=None
 for c in coeffs:
  common=c.p if common is None else common.gcd(c.p)
  if common.total_degree()==0:break
 if common is None or common.total_degree()>0:return None
 return _functional_original(row)
basis=[];companions=[];pivots=[];nodes=[];cubics=[];pending=[];stage=time.monotonic()
for i in range(480,609):pending.append({'source':i,'row':restriction(inputbasis[i]),'full':inputbasis[i],'reductions':[],'last':0})

def save():
 out={'status':'EXACT_QQ_LAURENT_ITERATED_S_COLON_EXPLORATION','source_binary':'work/2979_native_basis609.binary.gz','source_sha256':header['source_sha256'],'source_count':129,'zero_basis_count':len(basis),'new_cubic_count':len(cubics),'zero_basis_DAG':nodes,'cubic_DAG':[v[0]for v in cubics],'pending_sources':[r['source']for r in pending],'seconds':time.monotonic()-stage}
 Path('work/2985_iterated_cubic_extraction.json').write_text(json.dumps(out,indent=2)+'\n');return out

def add(row,full,pivot,node):
 assert not(evaluate(row,pivot)-one);assert all(not evaluate(row,p)for p in pivots);assert not(restriction(full)-row)
 basis.append(row);companions.append(full);pivots.append(pivot);node['pivot']=encpivot(pivot);nodes.append(copy.deepcopy(node))

for passno in range(60):
 before=len(basis);remaining=[]
 for position,rec in enumerate(pending):
  row,full=rec['row'],rec['full'];red=rec['reductions'];last=rec['last'];capped=False
  for j in range(last,len(basis)):
   co=evaluate(row,pivots[j])
   if time.monotonic()-stage>240 or(co and len(co.p)*len(companions[j].p)>2_000_000):capped=True;break
   if co:row=row-co*basis[j];full=full-co*companions[j];red.append([j,co.encode()])
   last=j+1
   if not row:break
  if not row:
   assert not restriction(full)
   if full:
    assert all(m[11]>0 for m in full.p.monoms());cubic=Laurent(full.p//g[11],full.x,full.e)
    cubics.append(({'source':rec['source'],'reductions':copy.deepcopy(red)},cubic));print('NEW_EXACT_S_DIVIDED_CUBIC',len(cubics),len(cubic.p),time.monotonic()-stage,flush=True)
  else:
   units=[]if capped else[(m,c)for m,c in row.groups().items()if c.unit()]
   if units:
    mon,co=min(units,key=lambda v:(len(v[1].p),abs(v[1].x)+abs(v[1].e),v[0]));scale=co.inverse_unit();add(row*scale,full*scale,mon,{'origin':'source','source':rec['source'],'reductions':red,'normalization':scale.encode()})
   else:rec.update(row=row,full=full,reductions=red,last=last);remaining.append(rec)
  if time.monotonic()-stage>240:remaining.extend(pending[position+1:]);break
 pending=remaining;save();print('ZERO_RESTRICTION_PASS',passno+1,len(basis),len(cubics),len(pending),time.monotonic()-stage,flush=True)
 if not pending or time.monotonic()-stage>240:break
 if len(basis)==before:
  found=False
  for rec in sorted((r for r in pending if r['last']==len(basis)),key=lambda v:len(v['row'].p))[:3]:
   f=functional_for(rec['row'])
   if f is None:continue
   pivot,proof=f;add(rec['row'],rec['full'],pivot,{'origin':'source','source':rec['source'],'reductions':rec['reductions'],'normalization':one.encode(),'functional_proof':proof});pending.remove(rec);found=True;print('ZERO_RESTRICTION_FUNCTIONAL_ADDED',len(basis),time.monotonic()-stage,flush=True);break
  if not found:
   eligible=sorted((r for r in pending if r['last']==len(basis)),key=lambda v:len(v['row'].p))
   for aa,bb in itertools.combinations(eligible[:10],2):
    row=aa['row']+bb['row'];f=functional_for(row)
    if f is None:continue
    pivot,proof=f;add(row,aa['full']+bb['full'],pivot,{'origin':'pair_source_sum','sources':[aa['source'],bb['source']],'reductions':aa['reductions']+bb['reductions'],'normalization':one.encode(),'functional_proof':proof});found=True;print('ZERO_RESTRICTION_PAIR_FUNCTIONAL_ADDED',len(basis),time.monotonic()-stage,flush=True);break
  if not found:print('BOUNDED_FUNCTIONAL_SEARCH_INCONCLUSIVE',flush=True);break
summary=save()
cache=Path('work/2985_iterated_cubic.binary.gz');tmp=Path(str(cache)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as stream:
 pickle.dump(summary,stream,protocol=5)
 for trace,cubic in cubics:codec.dump_element(stream,cubic,verify=True,context=ctx)
 for z,f in zip(basis,companions):codec.dump_element(stream,z,verify=True,context=ctx);codec.dump_element(stream,f,verify=True,context=ctx)
 for rec in pending:
  pickle.dump({k:v for k,v in rec.items()if k not in ('row','full')},stream,protocol=5);codec.dump_element(stream,rec['row'],verify=True,context=ctx);codec.dump_element(stream,rec['full'],verify=True,context=ctx)
 pickle.dump({'roundtrips_exact':True,'cubic_count':len(cubics),'zero_basis_count':len(basis),'pending_count':len(pending)},stream,protocol=5)
tmp.replace(cache)
print('EXACT_CUBIC_EXTRACTION_CACHE_SAVED',len(cubics),len(basis),len(pending),time.monotonic()-stage,flush=True)
