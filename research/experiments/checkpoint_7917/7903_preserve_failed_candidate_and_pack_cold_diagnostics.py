from pathlib import Path
import json,hashlib,gzip,shutil,time
c=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert c['active_prefix']=='/tmp/as4-research/7800_S21_original_L_batch30' and c['completed_unit_pivots_from_original_PL_root']==159
p=Path('/tmp/as4-research/7800_S21_original_L_batch31_matrix.bin.gz.incomplete');assert p.is_file() and p!=Path(c['active_prefix']+'_matrix.bin.gz');failed=dict(status='FAILED_UNVERIFIED_NONACTIVE_CANDIDATE_FREE_SPACE_GUARD_NO_COMPLETE_MATRIX_OR_EQUIVALENCE_PROOF',path=str(p),compressed_bytes=p.stat().st_size,compressed_sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),parent_unchanged_and_still_active=c['active_prefix'],input_raw_sha256=c['active_raw_sha256'],complete_output_created=False,completed_Gauss_steps_added=0,log='work/7800_S21_original_L_batch31_produce.txt',full_source_construction_was_checked_before_stream=True)
trace=Path('/tmp/as4-research/7800_S21_original_L_batch31_trace.bin.gz');dest=Path('work/7903_failed_cycle31_partial_literal_trace.bin.gz');shutil.copy2(trace,dest);failed['partial_trace_preserved']=str(dest);failed['partial_trace_is_complete_proof']=False
shutil.copy2('work/7800_S21_original_L_batch31_produce.txt','work/7903_failed_cycle31_space_guard_produce.txt');shutil.copy2('work/7800_cycle31_multi_source_run.txt','work/7903_failed_cycle31_space_guard_manager.txt');Path('work/7903_failed_candidate_reclamation.json').write_text(json.dumps(failed,indent=2)+'\n');p.unlink();trace.unlink()
records=[]
for name in ['7481_virtual260_degree4_anchor_constraints.json','7490_virtual260_degree4_eleven_anchor_constraints.json','7506_lazy259_degree3_point_constraints.json','7502_virtual260_degree4_fifteen_anchor_constraints.json']:
 p=Path('/tmp/as4-research')/name;q=Path(str(p)+'.gz');tmp=Path(str(q)+'.incomplete');assert p.is_file() and not q.exists() and not tmp.exists();h=hashlib.sha256()
 with p.open('rb')as src,gzip.open(tmp,'wb',compresslevel=6)as dst:
  while b:=src.read(1024*1024):h.update(b);dst.write(b)
 hh=hashlib.sha256()
 with gzip.open(tmp,'rb')as f:
  while b:=f.read(1024*1024):hh.update(b)
 assert hh.hexdigest()==h.hexdigest();tmp.rename(q);records.append(dict(raw_path=str(p),packed_path=str(q),raw_bytes=p.stat().st_size,packed_bytes=q.stat().st_size,raw_sha256=h.hexdigest(),restore_command='gzip -dc '+str(q)+' > '+str(p)));p.unlink()
Path('work/7903_cold_diagnostic_JSON_lossless_packing.json').write_text(json.dumps(dict(status='PASS_ALL_ORIGINAL_COLD_DIAGNOSTIC_BYTES_PRESERVED_FULL_RAW_SHA_EQUAL_BEFORE_RAW_RECLAIM',records=records,active_exact_source_pools_physical_bases_root_and_operators_unchanged=True),indent=2)+'\n');print('COLD_DIAGNOSTIC_LOSSLESS_PACK_PASS',records)
