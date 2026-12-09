from pathlib import Path
p=Path('work/2972_resumed_functional_unit_quartic.py').read_text()
p=p[:p.index("with gzip.open('work/2967_original_Pfaffian_block_seed_cache")]+'''import pickle
from work_dummy import unused
'''.replace('from work_dummy import unused\n','')+'''sys.path.insert(0,'work')
from importlib import import_module
codec=import_module('2977_native_polynomial_binary')
cachepath=Path('work/2981_functional_quartic.binary.gz')
inputcache=cachepath if cachepath.exists() else Path('work/2979_native_basis609.binary.gz')
with gzip.open(inputcache,'rb') as stream:
 header=pickle.load(stream);assert header['source_sha256']==source_hash
 basis=[]
 for i in range(header['basis_count']):
  packed,x,e=pickle.load(stream);basis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e))
 resume_pending=[]
 for i in range(header.get('pending_count',0)):
  meta=pickle.load(stream);packed,x,e=pickle.load(stream);meta['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e);resume_pending.append(meta)
 footer=pickle.load(stream);assert footer['completed_basis_records']==len(basis) and footer['all_polynomial_roundtrips_exact']
resume=header['summary'];pivots=[decpivot(p)for p in resume['pivots']];nodes=resume['basis_DAG'];done=set(resume['done_sources']);zero_relations=resume['zero_row_relations'];frequencies={}
for row in sources:
 for mon in set(m[:12]for m in row.p.to_dict()):frequencies[mon]=frequencies.get(mon,0)+1
print('RESUME_BINARY_FUNCTIONAL_UNIT_QUARTIC',len(basis),len(done),len(resume_pending),time.monotonic()-start,flush=True)
pending=resume_pending or [{'source':i,'row':sources[i],'reductions':[],'last':0}for i in sorted(set(range(len(sources)))-done,key=lambda i:len(sources[i].p))]
stage=time.monotonic()
'''+p[p.index('def save():'):p.index("P=nn['SS']")]
p=p.replace('2972','2981').replace('>360','>180')
a=p.index('cachetmp=Path(str(cachepath)')
p=p[:a]+'''cachetmp=Path(str(cachepath)+'.tmp')
with gzip.open(cachetmp,'wb',compresslevel=1)as stream:
 pickle.dump({'format':'AS4_NATIVE_INTEGER_POLYNOMIAL_CACHE_V1','source_sha256':source_hash,'basis_count':len(basis),'summary':summary,'pending_count':len(pending)},stream,protocol=5)
 for i,row in enumerate(basis):
  codec.dump_element(stream,row,verify=True,context=ctx)
  if i%100==0:print('BINARY_BASIS_ROUNDTRIP',i,time.monotonic()-stage,flush=True)
 for rec in pending:
  pickle.dump({k:v for k,v in rec.items()if k!='row'},stream,protocol=5);codec.dump_element(stream,rec['row'],verify=True,context=ctx)
 pickle.dump({'completed_basis_records':len(basis),'all_polynomial_roundtrips_exact':True,'completed_pending_records':len(pending)},stream,protocol=5)
cachetmp.replace(cachepath)
print('BINARY_CACHE_SAVED_WITH_PENDING_STATES',len(basis),len(pending),cachepath.stat().st_size,time.monotonic()-stage,flush=True)
'''
# First run must read recovered 609 rather than a renamed nonexistent predecessor.
p=p.replace("Path('work/2979_native_basis609.binary.gz')","Path('work/2979_native_basis609.binary.gz')")
Path('work/2981_binary_functional_unit_quartic.py').write_text(p)
