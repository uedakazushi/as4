from pathlib import Path
p=Path('work/3025_D0_univariate_unit_module.py').read_text();a=p.index("with gzip.open('work/2979_native_basis609.binary.gz'");b=p.index('def qpoly(');c=p.index("pending=[{'source':i,'row':p");d=p.index('def add(')
load='''with gzip.open('work/3025_D0_univariate_unit_module.binary.gz','rb')as stream:
 old=pickle.load(stream);basis=[]
 for i in range(old['basis_count']):
  packed,x,e,loc=pickle.load(stream);basis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 pending=[]
 for i in range(len(old['pending_sources'])):
  meta=pickle.load(stream);packed,x,e,loc=pickle.load(stream);meta['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);pending.append(meta)
 assert pickle.load(stream)['roundtrips_exact']
for row in basis:assert row.e==0 and row.loc[1:]==(0,0)and all(m[-1]==0 for m in row.p.monoms())
nodes=old['basis_DAG'];pivots=[decpivot(v)for v in old['pivots']];descriptors=old['source_descriptors'];done=set(old['done_sources']);zero_relations=old['zero_relations'];stage=time.monotonic();print('D0_UNIVARIATE_RESUME',len(basis),len(pending),[(r['source'],r['last'],len(r['row'].p))for r in pending[:8]],time.monotonic()-start,flush=True)
'''
p=p[:a]+p[b:c]+load+p[d:];p=p.replace('3025','3026').replace("gzip.open('work/3026_D0_univariate_unit_module.binary.gz','rb')","gzip.open('work/3025_D0_univariate_unit_module.binary.gz','rb')").replace('>8_000_000','>32_000_000')
Path('work/3026_resumed_D0_univariate_unit_module.py').write_text(p)
