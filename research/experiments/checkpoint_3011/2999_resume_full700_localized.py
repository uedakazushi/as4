from pathlib import Path
p=Path('work/2994_DLC_localized_zero_module.py').read_text();a=p.index("with gzip.open('work/2992_iterated_cubic.binary.gz'");b=p.index('def save():',a)
load='''with gzip.open('work/2995_iterated_cubic.binary.gz','rb')as stream:
 old=pickle.load(stream);cubics=[]
 for node in old['cubic_DAG']:
  rec,x,e,loc=pickle.load(stream);cubics.append((node,Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc)))
 basis=[];companions=[]
 for i in range(old['zero_basis_count']):
  rec,x,e,loc=pickle.load(stream);basis.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc));rec,x,e,loc=pickle.load(stream);companions.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc))
 pending=[]
 for i in range(len(old['pending_sources'])):
  meta=pickle.load(stream);rec,x,e,loc=pickle.load(stream);meta['row']=Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc);rec,x,e,loc=pickle.load(stream);meta['full']=Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc);pending.append(meta)
 footer=pickle.load(stream);assert footer['roundtrips_exact']
header={'source_sha256':old['source_sha256']};nodes=old['zero_basis_DAG'];pivots=[decpivot(n['pivot'])for n in nodes];stage=time.monotonic()
def restriction(row):return Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e,row.loc)
print('RESUME_FULL700_LOCALIZED_ZERO_MODULE',len(basis),len(cubics),len(pending),time.monotonic()-start,flush=True)
'''
p=p[:a]+load+p[b:];p=p.replace('2994','2999').replace("'source_count':129","'source_count':43").replace('>2_000_000','>10_000_000').replace('>150','>180')
Path('work/2999_resumed_full700_DLC_zero_module.py').write_text(p)
