from pathlib import Path
p=Path('work/2994_DLC_localized_zero_module.py').read_text();a=p.index("with gzip.open('work/2992_iterated_cubic.binary.gz'");b=p.index('def save():',a)
source=Path('work/2981_binary_functional_unit_quartic.py').read_text();source=source[source.index("with gzip.open('work/2960_cubic_cache"):source.index('assert len(sources)==700;digest=')]
load='''with gzip.open('work/2979_native_basis609.binary.gz','rb')as stream:
 original_header=pickle.load(stream);seedfull=[]
 for i in range(464):
  rec,x,e=pickle.load(stream);seedfull.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e))
with gzip.open('work/2994_iterated_cubic.binary.gz','rb')as stream:
 old=pickle.load(stream);cubics=[]
 for node in old['cubic_DAG']:
  rec,x,e,loc=pickle.load(stream);cubics.append((node,Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc)))
 qb=[];qf=[]
 for i in range(old['zero_basis_count']):
  rec,x,e,loc=pickle.load(stream);qb.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc));rec,x,e,loc=pickle.load(stream);qf.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc))
 assert not old['pending_sources'];footer=pickle.load(stream);assert footer['roundtrips_exact']
def restriction(row):return Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e,row.loc)
basis=[restriction(row)for row in seedfull]+qb;companions=seedfull+qf;pivots=[decpivot(v)for v in original_header['summary']['pivots'][:464]]+[decpivot(n['pivot'])for n in old['zero_basis_DAG']]
nodes=[{'origin':'verified_original_zero_block_seed','seed_index':i,'pivot':encpivot(pivots[i])}for i in range(464)]+[{'origin':'verified_localized_zero_block_seed','seed_index':i,'pivot':encpivot(pivots[464+i]),'source_file':'work/2994_iterated_cubic_extraction.json'}for i in range(len(qb))]
header={'source_sha256':original_header['source_sha256']};done=set(original_header['summary']['done_sources']);pending=[{'source':i,'row':restriction(sources[i]),'full':sources[i],'reductions':[],'last':0}for i in sorted(set(range(700))-done,key=lambda i:len(sources[i].p))];stage=time.monotonic();print('FULL700_ZERO_MODULE_RESUME',len(basis),len(cubics),len(pending),time.monotonic()-start,flush=True)
'''
p=p[:a]+source+load+p[b:];p=p.replace('2994','2995').replace("gzip.open('work/2995_iterated_cubic.binary.gz','rb')","gzip.open('work/2994_iterated_cubic.binary.gz','rb')").replace("'source_file':'work/2995_iterated_cubic_extraction.json'","'source_file':'work/2994_iterated_cubic_extraction.json'")
p=p.replace("'source_count':129","'source_count':43").replace("'source_binary':'work/2979_native_basis609.binary.gz'","'source_binary':'full700_original_sources_plus_2994_localized_zero_block'")
Path('work/2995_full700_DLC_zero_module.py').write_text(p)
