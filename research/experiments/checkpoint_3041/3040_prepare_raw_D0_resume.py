from pathlib import Path
p=Path('work/3038_raw_height_aware_D0_univariate_module.py').read_text().replace('==0and','==0 and');a=p.index("pending=[{'source':i,'row':p");b=p.index('def add(',a)
load='''with gzip.open('work/3038_D0_univariate_unit_module.binary.gz','rb')as stream:
 cached=pickle.load(stream);assert cached['source_count']==len(sources)and cached['source_descriptors']==descriptors and cached['base_units']==['xi','xi-2','xi+2'];basis=[]
 for i in range(cached['basis_count']):
  packed,x,e,loc=pickle.load(stream);row=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);assert row.e==0 and row.loc[2]==0;basis.append(row)
 pending=[]
 for i in range(len(cached['pending_sources'])):
  rec=pickle.load(stream);packed,x,e,loc=pickle.load(stream);rec['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);pending.append(rec)
 assert pickle.load(stream)['roundtrips_exact']
nodes=cached['basis_DAG'];pivots=[decpivot(v)for v in cached['pivots']];done=set(cached['done_sources']);zero_relations=cached['zero_relations'];stage=time.monotonic();print('RAW_D0_MODULE_RESUME',len(basis),len(pending),len(sources),time.monotonic()-start,flush=True)
'''
p=p[:a]+load+p[b:];p=p.replace('cost[0]<100 and cost[1]<10','cost[0]<5000 and cost[1]<64');p=p.replace('3038','3040').replace("gzip.open('work/3040_D0_univariate_unit_module.binary.gz','rb')","gzip.open('work/3038_D0_univariate_unit_module.binary.gz','rb')")
Path('work/3040_resumed_raw_D0_univariate_module.py').write_text(p)
