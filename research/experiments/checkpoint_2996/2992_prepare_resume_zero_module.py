from pathlib import Path
p=Path('work/2985_pair_zero_restriction_cubic.py').read_text();a=p.index("with gzip.open('work/2979_native_basis609.binary.gz'");b=p.index('def save():');wrapper=p[p.index('_functional_original=functional_for'):p.index('basis=[];companions=[]')]
load='''with gzip.open('work/2985_iterated_cubic.binary.gz','rb')as stream:
 old=pickle.load(stream);cubics=[]
 for node in old['cubic_DAG']:
  rec,x,e=pickle.load(stream);cubics.append((node,Laurent(codec.unpack_polynomial(rec,ctx),x,e)))
 basis=[];companions=[]
 for i in range(old['zero_basis_count']):
  rec,x,e=pickle.load(stream);basis.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e));rec,x,e=pickle.load(stream);companions.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e))
 pending=[]
 for i in range(len(old['pending_sources'])):
  meta=pickle.load(stream);rec,x,e=pickle.load(stream);meta['row']=Laurent(codec.unpack_polynomial(rec,ctx),x,e);rec,x,e=pickle.load(stream);meta['full']=Laurent(codec.unpack_polynomial(rec,ctx),x,e);pending.append(meta)
 footer=pickle.load(stream);assert footer['roundtrips_exact']
header={'source_sha256':old['source_sha256']};nodes=old['zero_basis_DAG'];pivots=[decpivot(n['pivot'])for n in nodes];stage=time.monotonic()
def restriction(row):return Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e)
def primitive(row):
 common=None
 for c in row.groups().values():
  common=c.p if common is None else common.gcd(c.p)
  if common.total_degree()==0:return True
 return False
print('RESUME_ZERO_MODULE_WITH_PENDING',len(basis),len(cubics),len(pending),time.monotonic()-start,flush=True)
'''
p=p[:a]+wrapper+load+p[b:];p=p.replace('2985','2992');p=p.replace("gzip.open('work/2992_iterated_cubic.binary.gz','rb')","gzip.open('work/2985_iterated_cubic.binary.gz','rb')")
p=p.replace("if r['last']==len(basis)),key=", "if r['last']==len(basis) and primitive(r['row'])),key=")
p=p.replace(")[:3]:", ")[:12]:")
Path('work/2992_resumed_primitive_zero_module.py').write_text(p)
