from pathlib import Path
prefix=Path('work/3118_global_all472_sparse_Markowitz.py').read_text().split('rows=[L(p).groups().copy()')[0]
exec(compile(prefix,'exact_global_sources_and_tools','exec'))
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary')
# Coefficient dictionaries preserve compact degree; all arithmetic remains in the fixed DLC ring.
rows=[L(p).groups().copy()for p in sources+targets];n=len(sources);active=set(range(n));incidence={}
for i,row in enumerate(rows):
 for m in row:incidence.setdefault(m,set()).add(i)
known=[];knownpiv=[];completed=0
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:
 header=pickle.load(st)
 for i in range(header['basis_count']):
  rec,x,e=pickle.load(st);p=codec.unpack_polynomial(rec,ctx);br=L(p,x,e).groups();pd=header['summary']['pivots'][i]
  if pd['kind']=='coordinate':pv=[(tuple(pd['monomial']),one)]
  else:pv=[(tuple(m),decode(q))for m,q in pd['weights']]
  assert not(sum((w*br.get(m,zero)for m,w in pv),zero)-one)
  candidates=set()
  for m,w in pv:candidates.update(incidence.get(m,set()))
  for h in list(candidates):
   row=rows[h];co=sum((w*row.get(m,zero)for m,w in pv),zero)
   if not co:continue
   for m in row:incidence[m].discard(h)
   row=dict(row)
   for m,b in br.items():
    z=row.get(m,zero)-co*b
    if z:row[m]=z
    else:row.pop(m,None)
   rows[h]=row
   for m in row:incidence.setdefault(m,set()).add(h)
   if h<n and not row:active.discard(h)
  known.append(br);knownpiv.append(pv);completed=i+1
  if completed%25==0 or completed in [464,480,609]:print('KNOWN_UNIT_SEED_PROJECTED',completed,len(active),max((len(rows[h])for h in active),default=0),[len(rows[h])for h in range(n,n+5)],time.monotonic()-start,flush=True)
  if time.monotonic()-start>170:break
print('PRECONDITIONED_SPARSE_MODULE_STAGE_DONE',completed,len(active),[len(rows[h])for h in range(n,n+5)],time.monotonic()-start,flush=True)
summary={'status':'EXACT_QQ_CACHED_SOURCE_PRECONDITIONING_NOT_FRESH_PROOF','source_count':n,'known_seed_rows_projected':completed,'known_seed_file':'work/2979_native_basis609.binary.gz','active_source_count':len(active),'five_target_residual_widths':[len(rows[h])for h in range(n,n+5)],'seconds':time.monotonic()-start,'trace_storage':'Deterministic exact reductions by published known609pivot block; coefficient traces omitted from exploratory cache and can be recomputed.'}
Path('work/3123_preconditioned_scalar_module.json').write_text(json.dumps(summary,indent=2)+'\n')
with gzip.open('work/3123_preconditioned_scalar_module.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(summary,st,protocol=5);pickle.dump(sorted(active),st,protocol=5)
 for h in sorted(active)+list(range(n,n+5)):pickle.dump({'source':h,'row':{m:c.encode()for m,c in rows[h].items()}},st,protocol=5)
print('PRECONDITIONED_SPARSE_CACHE_SAVED',time.monotonic()-start,flush=True)
