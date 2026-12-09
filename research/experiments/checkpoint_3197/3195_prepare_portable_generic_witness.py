from pathlib import Path
import json,gzip,pickle,sys,hashlib
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');L,z0,z1,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary')
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:header=pickle.load(st)
with gzip.open('work/3188_primitive_generic_plane_elimination.binary.gz','rb')as st:gauss=pickle.load(st)
selected=gauss['initial_selected_source_indices'];target_indices=[0,1,2,3,4,8,9];expected_sources={};expected_targets={}
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 meta=pickle.load(st);n=meta['source_count'];nt=meta['target_count']
 for i in range(n+nt):
  p,x,e,loc=pickle.load(st)
  if i in selected or i>=n and i-n in target_indices:
   r=L(codec.unpack_polynomial(p,ctx),x,e,loc).encode()
   if i<n:expected_sources[str(i)]=r
   else:expected_targets[str(i-n)]=r
 assert pickle.load(st)['complete']
assert len(expected_sources)==49 and len(expected_targets)==7
w={'scope':'WIP generic coefficient row proof data; no global closed-parameter necessity assertion. Original sources and unit594prefix freshly replayed in3185.','source700_sha256':header['source_sha256'],'basis_DAG':header['summary']['basis_DAG'][:594],'prefix_pivots':header['summary']['pivots'][:594],'source_pool_descriptors':meta['source_pool_metadata']['pool_descriptors'],'target_forms':meta['source_pool_metadata']['target_forms'],'initial_selected_source_indices':selected,'expected_projected_sources':expected_sources,'expected_projected_targets':expected_targets,'original594_fresh_replay':json.loads(Path('work/3185_fresh_original_prefix594_replay.json').read_text())}
with gzip.open('work/3195_portable_generic_prefix_and_projection_witness.json.gz','wt')as st:json.dump(w,st,indent=2)
p=Path('work/3195_portable_generic_prefix_and_projection_witness.json.gz');print('PORTABLE_GENERIC_PREFIX_WITNESS',p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest())
