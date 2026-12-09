from pathlib import Path
s=Path('work/8334_zero_aux_aware_nested_compressed_loader.py').read_text()
s=s.replace("['protected_source_E_complete_image','literal_unit_trace24_complete_image','literal_multi_source_trace27_complete_image']","['protected_source_E_complete_image','literal_unit_trace24_complete_image','literal_multi_source_trace27_complete_image','functional_row_extension36_complete_image']")
old="   if d['kind']=='protected_source_E_complete_image':args="
new="   if d['kind']=='functional_row_extension36_complete_image':args=['work/8397_extension_V_W',parentpath,d['literal_trace_file'],f'/proc/self/fd/{fd}',logprefix+'_restore',d['input_raw_sha256'],d['literal_trace_raw_sha256'],expected,'restore']\n   elif d['kind']=='protected_source_E_complete_image':args="
assert old in s;s=s.replace(old,new);Path('work/8400_functional_extension_aware_complete_loader.py').write_text(s)
s=Path('work/8143_sparse_pool_R_circuit_compiler_with_subsets.py').read_text();anchor='  assert magic==0x41533454 and version in [21,24,27]'
branch='''  if magic==0x41533454 and version==36:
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
'''
assert anchor in s;s=s.replace(anchor,branch+anchor);s=s.replace("intermediate_source_subsets=sum(x['version']==35 for x in pool['bindings']))","intermediate_source_subsets=sum(x['version']==35 for x in pool['bindings']),injective_functional_row_extensions=sum(x['version']==36 for x in pool['bindings']))")
Path('work/8401_sparse_pool_R_compiler_with_functional_extensions.py').write_text(s)
