from pathlib import Path
p=Path('work/3068_raw_Lcurve_unit_module.py').read_text();a=p.index('pending=[');b=p.index('def add(',a)
block='''with gzip.open('work/3068_Lcurve_univariate_unit_module.binary.gz','rb')as st:
 cached=pickle.load(st);assert cached['source_count']==len(sources)and cached['source_descriptors']==descriptors and cached['base_units']==['xi','xi-1','xi-2'];basis=[]
 for i in range(cached['basis_count']):
  packed,x,e,loc=pickle.load(st);basis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 pending=[]
 for i in range(len(cached['pending_sources'])):
  rec=pickle.load(st);packed,x,e,loc=pickle.load(st);rec['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);pending.append(rec)
 assert pickle.load(st)['roundtrips_exact']
nodes=cached['basis_DAG'];pivots=[decpivot(p)for p in cached['pivots']];done=set(cached['done_sources']);zero_relations=cached['zero_relations'];stage=time.monotonic();print('RAW_LCURVE_MODULE_RESUME',len(basis),len(pending),time.monotonic()-start,flush=True)
'''
p=p[:a]+block+p[b:];p=p.replace('cost[0]<100 and cost[1]<10','cost[0]<500 and cost[1]<32');p=p.replace('3068','3070').replace("gzip.open('work/3070_Lcurve_univariate_unit_module.binary.gz','rb')","gzip.open('work/3068_Lcurve_univariate_unit_module.binary.gz','rb')");Path('work/3070_resumed_Lcurve_unit_module.py').write_text(p)
