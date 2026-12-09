from pathlib import Path
prefix=Path('work/3131_second_colon49_adaptive_affine_probe.py').read_text().split("print('ADAPTIVE49_MATRIX_UNIVERSE_READY'")[0]
exec(compile(prefix,'modular_sources_and_stratified_rows','exec'))
from array import array
mons=sorted(sample);where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),ncols,prime)
for j,p in enumerate(base_polys):
 for m,c in p.to_dict().items():
  for k,(ax,ae)in enumerate(source_shifts):
   mm=m[:-2]+(m[-2]+ax,m[-1]+ae);row=where.get(mm)
   if row is not None:A[row,3*j+k]=int(c)
for j,p in enumerate(target_polys):
 for m,c in p.to_dict().items():
  row=where.get(m)
  if row is not None:A[row,ns+j]=int(c)
print('GF_RESIDUAL_BLOCK_SAMPLE_READY',len(mons),ncols,time.monotonic()-start,flush=True);R,rank=A.rref();pc=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 pc.append(j);j+=1
source_pc=[(i,col)for i,col in enumerate(pc)if col<ns];source_free=[j for j in range(ns)if j not in pc];print('GF_RESIDUAL_BLOCK_SOURCE_PROFILE',len(source_pc),len(source_free),time.monotonic()-start,flush=True)
header={'format':'GF_NATIVE_COLUMN_RESIDUAL_BLOCK_V1','prime':prime,'names':[str(x)for x in g],'source_affine_multiple_count':ns,'target_count':len(target_polys),'source_base_count':len(base_polys),'target_descriptors':targetdesc,'source_normalizations':source_normalizations,'sample_rows':mons,'sample_source_pivot_columns':[col for i,col in source_pc],'source_pivot_rows':[i for i,col in source_pc],'original_sample_rank':rank,'matrix_width':ncols,'byteorder':sys.byteorder,'exponent_width_bytes':2,'coefficient_width_bytes':4,'scope':'Exact native GF polynomial residuals of all remaining columns, not sampled membership, not QQ proof.'}
zero_source=[];zero_target=[];nonzero_source=0;nonzero_target=0
path=Path('work/3133_second_colon49_full_residual_block.binary.gz');temp=Path(str(path)+'.tmp')
with gzip.open(temp,'wb',compresslevel=1)as st:
 pickle.dump(header,st,protocol=5);ra=array('I',(int(R[i,j])for i,col in source_pc for j in range(ncols)));pickle.dump({'source_pivot_R_rows':ra.tobytes()},st,protocol=5);del ra
 for pos,jj in enumerate(source_free+list(range(ns,ncols))):
  weights={jj:1}
  for i,col in source_pc:
   if R[i,jj]:weights[col]=(-int(R[i,jj]))%prime
  answer=modctx.constant(0)
  for h,p in enumerate(base_polys):
   a,b,c=(weights.get(3*h+k,0)for k in range(3))
   if a or b or c:answer=answer+p*(a+b*mg[-2]+c*mg[-1])
  if jj>=ns:answer=answer+target_polys[jj-ns]
  if not answer:
   if jj<ns:zero_source.append(jj)
   else:zero_target.append(jj)
  else:
   dd=answer.to_dict();ex=array('H');co=array('I')
   for m,c in dd.items():ex.extend(m);co.append(int(c))
   pickle.dump({'original_column':jj,'terms':len(dd),'exponents':ex.tobytes(),'coefficients':co.tobytes()},st,protocol=5)
   if jj<ns:nonzero_source+=1
   else:nonzero_target+=1
  if pos%100==0:print('GF_FULL_NATIVE_RESIDUAL_PROGRESS',pos,jj,nonzero_source,len(zero_source),len(answer),time.monotonic()-start,flush=True);st.flush()
 footer={'completed':True,'nonzero_source_columns':nonzero_source,'zero_source_columns':zero_source,'nonzero_target_columns':nonzero_target,'zero_target_columns':zero_target,'seconds':time.monotonic()-start};pickle.dump(footer,st,protocol=5)
temp.replace(path);summary={'status':'EXACT_GF_FULL_RESIDUAL_BLOCK_GENERATED_NOT_QQ_PROOF','sample_source_rank':len(source_pc),'sample_source_free_columns':len(source_free),'full_native_nonzero_residual_sources':nonzero_source,'full_native_nonzero_residual_targets':nonzero_target,'full_native_zero_residual_sources':len(zero_source),'full_native_zero_residual_targets':zero_target,'bytes':path.stat().st_size,'seconds':time.monotonic()-start};Path('work/3133_second_colon49_full_residual_block.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary,flush=True)
