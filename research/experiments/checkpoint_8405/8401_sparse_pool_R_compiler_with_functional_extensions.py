from pathlib import Path
import json,gzip,hashlib,struct,importlib.util
_spec=importlib.util.spec_from_file_location('literal_reader','work/7953_compile_discovery_traces_to_full_R_circuit.py')
_m=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_m)
Reader=_m.Reader;text=_m.text
def read_chain(ledger):
 ch=json.loads(Path(ledger).read_text());allops=[];initial=list(ch['initial_keys']) if 'initial_keys' in ch else None;expected=ch['projected_root_raw_sha256'];active=initial.copy() if initial is not None else None;nt=ch.get('targets') if initial is not None else None;bindings=[]
 for cycle in ch['cycles']:
  if cycle.get('kind')=='candidate_source_subset35':
   assert initial is not None and active is not None
   path=cycle['source_list_file'];raw=Path(path).read_bytes();h=hashlib.sha256(raw).hexdigest();assert h==cycle['source_list_raw_sha256']
   r=Reader(raw);assert (r.u32(),r.u32(),r.u32())==(0x41533453,35,21)
   assert r.text()==expected==cycle['input_raw_sha256']
   assert r.u32()==len(active)-nt and r.u32()==nt
   chosen=[r.u32()for _ in range(r.u32())];assert chosen and len(chosen)==len(set(chosen))
   assert chosen==[key for key in active[:-nt]if key in set(chosen)]
   assert r.u32()==2**32-1 and r.text()=='candidate_source_subset_all_parent_rows_and_targets_retained' and r.p==len(raw)
   assert cycle['completed_steps']==0 and cycle['output_source_count']==len(chosen)
   allops.append((4,0,{key:None for key in chosen}));active=chosen+active[-nt:];expected=cycle['output_raw_sha256']
   bindings.append(dict(trace=path,raw_sha256=h,version=35,steps=0,retained_sources=len(chosen),source_subset_only=True))
   continue
  path=(cycle.get('literal_trace_file') or cycle['output_prefix']+'_trace.bin.gz');raw=gzip.open(path,'rb').read()
  h=hashlib.sha256(raw).hexdigest();assert h==cycle['literal_trace_raw_sha256']
  r=Reader(raw);magic=r.u32();version=r.u32()
  if magic==0x41533445:
   assert version==28 and initial is not None and r.u32()==21 and r.text()==expected==cycle['input_raw_sha256']
   count=r.u32()
   for _ in range(count):
    destination=r.u32();weights={}
    for _ in range(r.u32()):
     donor=r.u32();w,s=r.item();assert w==0 and donor not in weights;weights[donor]=s
    allops.append((1,destination,weights))
   assert r.u32()==2**32-1 and r.text()=='protected_source_donors_only' and r.p==len(raw)
   assert cycle['completed_steps']==0;expected=cycle['output_raw_sha256']
   bindings.append(dict(trace=path,raw_sha256=h,version=28,steps=0,source_destination_operations=count))
   continue
  if magic==0x41533454 and version==36:
   ns,ntr=r.u32(),r.u32();assert 0<ns<=2000 and 0<ntr<=16
   assert r.text()==expected==cycle['input_raw_sha256'];synthetic=r.u64();n=r.u32();assert 0<n<=16;functional_rows=[]
   for _ in range(n):
    word,scalar=r.item();assert word!=synthetic and word not in functional_rows;functional_rows.append(word)
   keys=[r.u32()for _ in range(ns+ntr)];assert len(keys)==len(set(keys))
   if initial is None:initial=keys;nt=ntr;active=keys.copy()
   assert keys==active and ntr==nt and r.u32()==2**32-1
   expected=r.text();assert expected==cycle['output_raw_sha256']
   assert r.u32()==ns and r.u32()==ntr and r.text()=='injective_R_linear_functional_row_extension'and r.p==len(raw)
   assert cycle['completed_steps']==0 and cycle['output_source_count']==ns and cycle.get('source_AXPY_operations',0)==0
   bindings.append(dict(trace=path,raw_sha256=h,version=36,steps=0,injective_coordinate_extension_only=True,synthetic_word=synthetic,functional_rows=functional_rows))
   continue
  assert magic==0x41533454 and version in [21,24,27]
  ns,ntr=r.u32(),r.u32();assert r.text()==expected==cycle['input_raw_sha256']
  keys=[r.u32()for _ in range(ns+ntr)];assert len(set(keys))==len(keys)
  if initial is None:initial=keys;nt=ntr;active=keys.copy()
  assert active==keys and nt==ntr
  count=0
  if version==27:
   assert r.u32()==3;pc=r.u32();pr=r.u64();nd=r.u32();donors={}
   for _ in range(nd):
    key=r.u32();w,s=r.item();assert w==0 and key not in donors;donors[key]=s
   allops.append((1,pc,donors));pk,pivot=r.col();assert pk==pc and pr in pivot
   weights={}
   for _ in range(r.u32()):
    key,col=r.col();assert not col or list(col)==[pr]
    if col:weights[key]=col[pr]
   allops.append((2,pc,weights));active.remove(pc);count=1;assert r.u32()==2**32-1
  else:
   frames=r.u32()if version==24 else None
   while True:
    marker=r.u32()
    if marker==2**32-1:break
    assert marker==1 and r.u32()==count;pc=r.u32();pr=r.u64();pk,pivot=r.col();assert pc==pk and pr in pivot
    weights={}
    for _ in range(r.u32()):
     if version==21:key=r.u32();w,s=r.item();assert w==pr
     else:
      key,col=r.col();assert not col or list(col)==[pr]
      if not col:continue
      s=col[pr]
     assert key not in weights;weights[key]=s
    allops.append((2,pc,weights));active.remove(pc);count+=1
   if frames is not None:assert count==frames
  assert r.u32()==count==cycle['completed_steps'];expected=r.text();assert expected==cycle['output_raw_sha256']
  assert r.u32()==len(active)-nt and r.u32()==nt
  stop=r.text();assert r.p==len(raw)
  bindings.append(dict(trace=path,raw_sha256=h,version=version,steps=count,stop=stop))
 assert expected==ch['active_raw_sha256']
 return dict(initial=initial,nt=nt,ops=allops,active=active,final_sha=expected,full_input_sha=ch['full_parent_raw_sha256'],bindings=bindings)

def compile_sparse_pool(full_ledger,pool_ledger,output):
 full=read_chain(full_ledger);pool=read_chain(pool_ledger)
 assert full['nt']==pool['nt']and pool['full_input_sha']==full['final_sha']
 nt=full['nt'];targets=set(full['initial'][-nt:]);assert pool['initial'][-nt:]==full['initial'][-nt:]
 original_sources=set(full['active'][:-nt]);working=set(pool['initial'][:-nt]);assert working<=original_sources
 frozen=set();pending={};extra=[];flushed=0;deferred=0
 def flush(key):
  nonlocal flushed
  weights=pending.pop(key,{})
  if weights:
   assert key not in frozen and set(weights)<=frozen and key not in weights
   extra.append((1,key,weights));flushed+=1
 for typ,key,weights in pool['ops']:
  if typ==4:
   retained=set(weights);assert retained and retained<=working
   working=retained;pending={key:value for key,value in pending.items()if key in working}
   continue
  if typ==1:
   assert key in working and set(weights)<=working and key not in weights
   flush(key)
   for donor in weights:flush(donor)
   extra.append((1,key,weights))
  else:
   assert typ==2 and key in working and set(weights)<=(working|targets)-{key}
   flush(key);working.remove(key);frozen.add(key)
   for dest,coefficient in weights.items():
    if dest in targets:extra.append((3,dest,{key:coefficient}))
    else:
     assert dest in working
     table=pending.setdefault(dest,{});assert key not in table;table[key]=coefficient;deferred+=1
 # Only target differences matter. Unused working-source updates need not be flushed.
 allops=full['ops']+extra;need=set();keep=[]
 for typ,key,weights in reversed(allops):
  if typ==3:
   assert key in targets and len(weights)==1;need.update(weights);keep.append((typ,key,weights))
  elif typ==2:
   chosen={j:v for j,v in weights.items()if j in targets or j in need};need.discard(key)
   if chosen:need.add(key);keep.append((typ,key,chosen))
  else:
   assert typ==1
   if key in need:need.update(weights);keep.append((typ,key,weights))
 keep.reverse();assert len(keep)<=10000,'explicit existing full R checker operation bound'
 initial=full['initial'];ns=len(initial)-nt
 raw=struct.pack('<IIIII',0x41533457,31,21,ns,nt)+text(full['full_input_sha'])+struct.pack('<'+'I'*len(initial),*initial)+struct.pack('<I',len(keep))
 for typ,key,weights in keep:
  raw+=struct.pack('<III',typ,key,len(weights))
  for donor,coefficient in weights.items():raw+=struct.pack('<I',donor)+coefficient
 raw+=struct.pack('<I',2**32-1)+text('all_full_actual_targets_must_be_zero');Path(output).write_bytes(gzip.compress(raw,mtime=0));sha=hashlib.sha256(raw).hexdigest()
 report=dict(status='CANDIDATE_SPARSE_SOURCE_POOL_TO_FULL_ORIGINAL_R_CIRCUIT_FULL_TARGET_CHECK_REQUIRED',full_original_input_raw_sha256=full['full_input_sha'],verified_complete_source_parent_raw_sha256=full['final_sha'],pool_root_sources=len(pool['initial'])-nt,pool_retired_pivots_retained_as_global_sources=sorted(frozen),pool_source_update_coefficients_deferred=deferred,pooled_multi_pivot_source_flushes=flushed,pool_source_and_target_R_operations=len(extra),full_prefix_R_operations=len(full['ops']),final_pruned_R_operations=len(keep),final_needed_original_source_keys=sorted(need),circuit_raw_sha256=sha,circuit_file=output,all_full_actual_targets_zero_not_yet_checked=True,full_prefix_trace_bindings=full['bindings'],pool_trace_bindings=pool['bindings'],source_subset_not_claimed_to_equal_full_source_module=True,intermediate_source_subsets=sum(x['version']==35 for x in pool['bindings']),injective_functional_row_extensions=sum(x['version']==36 for x in pool['bindings']))
 Path(output+'.json').write_text(json.dumps(report,indent=2)+'\n');return report
if __name__=='__main__':
 import sys
 print(json.dumps(compile_sparse_pool(*sys.argv[1:4])))
